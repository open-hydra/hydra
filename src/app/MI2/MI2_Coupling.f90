!> The exchange between MOSE and the two condensed solvers of hydra-MI2.
!
!  The gas is the ledger of every exchange. A condensed mass that leaves its solver enters the gas's books at the
!  solver's energy plus its datum offset; a record (a reaction of the coupling file) turns it into gas species; a
!  condensed product of that record born in another solver leaves the gas's books at the receiver's energy plus its own
!  offset. So a route between two solvers needs no code of its own: it is a record, read from the file ATLAS writes.
!
!  Within a coupling step:
!    MOSExIGLOO, MOSExICE : the gas state a condensed solver steps on
!    IGLOOxMOSE, ICExMOSE : what it hands the gas, into MOSE's residual at every Runge-Kutta stage
!  What one cell hands the gas is written once, in the cell kernels IGLOO_Cell, ICE_Cell and Removal_Cell; the
!  injection applies them, IGLOO_Handed, ICE_Handed and Removals_Handed sum them for the books (hydraMI2_Report).
!
!  What lands outside a solver's step goes through a channel (hydraMI2_Channels):
!    removed(g)  ICE family g -> gas: what its burn-out removed (take_removed after each ICE step)
!    iceMean(g)  a time-accurate ICE block of several steps hands the gas its steps' dt-weighted mean
!    gen(c)      IGLOO material -> ICE family: the mass a record of the material generates, born in the family
!  They go as rates when MOSE or ICE steps in pseudo-time (handRates), as amounts when both are time-accurate.
!
!  When MOSE starts on its coarse grids, IGLOO and ICE still see its finest grid, filled from the level MOSE steps
!  (Fill_Finest_Grid), and that level takes what they hand the gas restricted to it: the cell kernels' rates summed over
!  each coarse cell's sub-cells (Before_MOSE_Iteration).
!
!  On a cut-overlap mesh (boundary codes 105/106) every point of the domain belongs to one of MOSE's cells: the cells
!  the coupler counts, and the volume each stands for, come from MOSE's cut cells (Setup_Cut_Map). ICE and IGLOO must
!  hold the same cut cells (Check_Cut_Agreement, Check_Cut_Agreement_IGLOO); what they hand the gas and what the gas
!  and the channels hand them are read and written at the cell that holds a merged pair (ICE: per unit volume of the
!  pair; IGLOO: the pair's absolute amounts, its rates per unit volume of the pair), and never at a retired cell.
module hydraMI2_Mod_Coupling
  use iso_fortran_env,   only: R8 => real64
  use hydraMI2_Channels, only: channel_t
  use IGLOO_data_block,  only: obj_eulerblock

  implicit none
  private

  public :: source_state_t, handed_t, removals_t, gen_t, restricted_t, vol_t
  public :: Setup_ICE_Coupling, Setup_IGLOO_Coupling, Set_IGLOO_Switches, Setup_Cut_Map
  public :: Check_Cut_Agreement, Check_Cut_Agreement_IGLOO
  public :: Gas_State_From_Prim, Gas_Field_For_IGLOO, MOSExIGLOO, MOSExICE, IGLOOxMOSE, ICExMOSE
  public :: Check_IGLOO_Sources, Check_ICE_Sources, Check_Shortage
  public :: IGLOO_Handed, ICE_Handed, Removals_Handed
  public :: Removed_Store_Setup, Removals_Timed
  public :: Open_Removals, Close_Removals, After_ICE_Step, ICE_Block_Mean, Take_ICE_Removals, Add_ICE_Means
  public :: IGLOO_Gen_Accumulate, IGLOO_Gen_Deliver
  public :: Relaxation_Take_Whole, Relaxation_Store_Live
  public :: Write_Relaxation_Store, Read_Relaxation_Store, Drop_Relaxation_Store
  public :: Before_MOSE_Iteration, Fill_Finest_Grid, Evaluate_Gas_Once, Restricted_Totals

  !> The sources a condensed solver last produced. They stay in force, and MOSE keeps reading them, until that
  !  solver's next solve: a cycle with X-iter = 0 runs on frozen sources. cycle = 0 for sources a restart read back.
  type :: source_state_t
    logical :: ready    = .false.   ! the solver has produced sources MOSE may read
    logical :: eulerian = .false.   ! IGLOO only: they were produced under the Eulerian coupling mode
    integer :: cycle    = 0         ! the (cycle, coupling step) that produced them
    integer :: step     = 0
  end type source_state_t

  !> What a condensed solver hands the gas, summed over the domain (a rate, or an amount): the mass of each gas
  !  species (allocated when a material converts), momentum, energy, and the part of the energy that is datum offsets.
  type :: handed_t
    real(R8), allocatable :: mass(:)
    real(R8) :: mom(3) = 0._R8, energy = 0._R8, datum = 0._R8
  end type handed_t

  !> What ICE's stored removals hand the gas over a MOSE block (Open_Removals ... Close_Removals): the rates in force
  !  over it (asRate), or the amounts its iterations handed (shared).
  type :: removals_t
    logical        :: asRate = .false., shared = .false.
    type(handed_t) :: h
  end type removals_t

  !> IGLOO's generated mass a MOSE block made, withheld from the gas and given to ICE (IGLOO_Gen_Deliver): its amounts
  !  (mass, momentum (3), energy on the gas's datum); under handRates the rates set in ICE (and the number); the cells
  !  of the block's iterations where a generated mass was born with no parcel's state.
  type :: gen_t
    real(R8) :: amount(5) = 0._R8, rate(6) = 0._R8
    integer  :: nNoState  = 0
  end type gen_t

  !> .true.: what lands between solver steps goes as rates; .false.: as amounts. Set by Setup_ICE_Coupling.
  logical, protected, public :: handRates = .false.

  !> The reaction guard (Reaction_Guard): how many times a cell held less of a consumed species than a reaction took
  !  over a stage, and the largest share it lacked.
  integer,  protected, public :: nMassLimited  = 0
  real(R8), protected, public :: worstShortage = 0._R8

  !> Inflow mass flow MOSExIGLOO handed IGLOO at its last call [kg/s], and the number of face records carrying it.
  real(R8), protected, public :: mdotHanded = 0._R8
  integer,  protected, public :: nHanded    = 0

  !> family -> parcel material id, built once after IGLOO setup (getSourceTerms needs it).
  integer, allocatable :: famMatID(:)

  !> Under-relaxation store: the residual IGLOOxMOSE last blended, per block.
  type :: res_block_t
    real(R8), allocatable :: res(:,:,:,:)
  end type res_block_t
  type(res_block_t), allocatable :: oldResidual(:)
  !> relaxLive: the store holds a source the gas received (blended in this run, or read back by a restart).
  !  relaxWhole: a restart without the store of its gas field: the first blend takes IGLOO's source whole, the gas
  !  restored having had it (blended from the empty store it would lose it over the ramp).
  logical :: relaxLive = .false., relaxWhole = .false.

  !> removed(g): what the burn-out of ICE family g removed and the gas has not received yet, per unit volume: the
  !  gas's mass, momentum (3), energy, then the generated mass (take_removed). Under rates timed: the store over the
  !  time it was made in is the rate in force. Restored by the hand-off file of a restart.
  type(channel_t), allocatable, public :: removed(:)

  !> iceMean(g): over a time-accurate ICE block, family g's dt*source, dt*heat, dt*gen_rate and dt, cell by cell,
  !  made into the block's rates after it (ICE_Block_Mean) when it made meanSteps > 1 steps.
  type(channel_t), allocatable :: iceMean(:)
  integer :: meanSteps = 0

  !> gen(c): the mass a record of an IGLOO material (from) generates, born in an ICE family (to): GEN_OF_PROCESS, the
  !  material's process record; GEN_OF_RELEASE, the release record of the material it carries, handed at burnout.
  !  d: the material's d-gen; dh: the generated material's datum offset in ICE. Its store: what the current MOSE
  !  block made (mass, momentum (3), energy on ICE's datum, number). genIGOn: one at least.
  integer, parameter :: GEN_OF_PROCESS = 1, GEN_OF_RELEASE = 2
  type(channel_t), allocatable :: gen(:)
  logical, protected, public   :: genIGOn = .false.
  integer :: nGenNoState = 0

  !> A value, or a vector w(q, cell), per cell of a block (interior cells).
  type :: vol_t
    real(R8), allocatable :: v(:,:,:)
  end type vol_t
  type :: cells_t
    real(R8), allocatable :: w(:,:,:,:)
  end type cells_t

  !> On a cut-overlap mesh (cutOn; Setup_Cut_Map), the volume each interior cell of MOSE stands for in a sum over the
  !  domain and in what ICE and the gas hand each other: MOSE's vol (a cut cell's open volume); at the cell MOSE holds a
  !  merged pair on, the pair's volume, and 0 at the pair's other cell; 0 at a retired cell (inside the block that owns
  !  the overlap: filled from it, never stepped). So every point is counted once. The counts and the total of the
  !  set-up's notice: cut cells, those of them merged in pairs, retired cells, the sum of cutVol. Not allocated without
  !  a cut: every sum then runs over every cell with MOSE's vol.
  logical,                  protected, public :: cutOn = .false.
  type(vol_t), allocatable, protected, public :: cutVol(:)
  integer,                  protected, public :: nCutCells = 0, nCutMerged = 0, nCutRetired = 0
  real(R8),                 protected, public :: cutVolume = 0._R8

  !> What the condensed solvers hand the gas, restricted from the finest grid to the coarser level MOSE steps (held,
  !  0: none), from the sources in force iglooAt and iceAt. In the residual's layout, summed over each coarse cell's
  !  sub-cells: igloo(b), IGLOO_Cell's absolute rates; ice(b, g), family g's ICE_Cell with its removals' rate, times
  !  the sub-cells' volume, over the coarse cell's (per volume, as ICExMOSE applies it); gen(b, c), generation channel
  !  c's rates (Gen_Packet), and genNoState(b) the sub-cells, once per material, whose generated mass took no parcel's
  !  state; eul(b, m), IGLOO's Eulerian fields weighted as its normalizeEUL defines them. ratio, the sub-cells per
  !  coarse cell along i, j, k, and vol, their volume, are those of the level they were set up for (level).
  type :: coarse_src_t
    integer :: level = 0, held = 0
    integer,              allocatable :: ratio(:,:)
    type(vol_t),          allocatable :: vol(:), genNoState(:)
    type(cells_t),        allocatable :: igloo(:), ice(:,:), gen(:,:)
    type(obj_eulerblock), allocatable :: eul(:,:)
    type(source_state_t)              :: iglooAt, iceAt
  end type coarse_src_t
  type(coarse_src_t) :: coarse
  !> The finest grid lags a coarser level MOSE stepped since its last fill.
  logical :: fineStale = .false.
  !> The finest grid's boundary records hold MOSE's evaluation of its gas (an iteration there, or a fill).
  logical :: gasEvaluated = .false.

  !> A total over block b of a quantity restricted to a coarse level by who (IGLOO or ICE): the finest grid's, the
  !  coarse level's, the sum of its magnitudes on the finest grid. The last restriction's, for the report.
  type :: restricted_t
    character(len=8)  :: who  = ''
    character(len=32) :: what = ''
    integer  :: b = 0
    real(R8) :: onFine = 0._R8, onCoarse = 0._R8, magnitude = 0._R8
  end type restricted_t
  type(restricted_t), allocatable :: totals(:)
  integer :: nTotals = 0

  character(len=*), parameter :: E_ = ' [ERROR] MI2: '

contains

  ! ---------------------------------------------------------------------------------------------
  ! Setup
  ! ---------------------------------------------------------------------------------------------

  !> ICE's side of the coupler, after ICE%setup: how what lands between steps goes (handRates), the chemistry of
  !  ICE's materials, the mass they generate (declared to ICE), the datum offsets, the removals' channels. ICE credits
  !  a material its energy at T_ref on its own datum: its table's, or cp*T.
  subroutine Setup_ICE_Coupling ( ICE_domain )
    use MOSE_Config_Types_m,    only: MOSE_time_scheme => obj_time_scheme
    use ICE_Advanced_Types_m,   only: ICE_domain_type
    use ICE_Global_m,           only: ICE_phase_prefix
    use ICE_Lib_Properties,     only: mat_lv
    use ICE_Config_Types_m,     only: ICE_condensed => obj_condensed, ICE_time_scheme => obj_time_scheme
    use ICE_Mod_Exchange,       only: set_generation
    use hydraMI2_Channels,      only: As_Rate
    use hydraMI2_Chemistry,     only: chemICE, IS_ICE, T_datum_ref, Load_Chemistry, Set_Datum_Offsets, &
                                      Set_Product_Datum, Report_Chemistry
    use hydraMI2_Fractions,     only: Setup_Fractions_ICE
    implicit none
    type(ICE_domain_type), intent(in) :: ICE_domain
    character(len=64), allocatable :: names(:)
    real(R8),          allocatable :: eref(:), Lv(:)
    logical,           allocatable :: none(:)
    character(len=:),  allocatable :: why
    integer  :: m, nm, gs
    real(R8) :: dh

    handRates = As_Rate( MOSE_time_scheme%time_accurate, ICE_time_scheme%time_accurate )

    nm = size(ICE_condensed)
    allocate(names(nm), eref(nm), Lv(nm), none(nm))
    none = .false.
    do m = 1, nm
      names(m) = ICE_condensed(m)%name
      eref(m)  = ICE_Energy( m, T_datum_ref )
      Lv(m)    = mat_lv( ICE_condensed(m), T_datum_ref )
    enddo
    call Load_Chemistry( IS_ICE, ICE_phase_prefix, names, ICE_condensed(:)%evapSelect > 0, &
                         ICE_condensed(:)%combSelect > 0, none, none )
    call Set_Datum_Offsets( IS_ICE, eref, Lv, eref )
    ! what each material reads of the gas around its drops: its vapour, or the oxidiser of its burning
    call Setup_Fractions_ICE()

    ! the mass ICE's burning materials generate, which ICE makes itself, in the family of the generated material
    do m = 1, nm
      if ( .not. chemICE%mat(m)%process%generates ) cycle
      call Gen_Family( trim(names(m)), chemICE%mat(m)%process%product, chemICE%mat(m)%process%phase, &
                       chemICE%mat(m)%process%hProduct, gs, dh )
      call set_generation( m, chemICE%mat(m)%process%product, chemICE%mat(m)%process%nuProduct, why )
      if ( len(why) > 0 ) then
        write(*,'(A)') E_//'ICE material '//trim(names(m))//' cannot generate '// &
          trim(chemICE%mat(m)%process%product)//': '//why
        error stop 1
      endif
      call Set_Product_Datum( IS_ICE, m, .false., dh )
      write(*,'(A,I0,A,ES15.7,A,ES12.4,A)') ' [MI2] ICE material '//trim(names(m))//' generates '// &
        trim(chemICE%mat(m)%process%product)//' (family ', gs, '): ', chemICE%mat(m)%process%nuProduct, &
        ' kg per kg burnt, d-gen ', ICE_condensed(m)%dGen, ' m'
    enddo
    call Report_Chemistry( IS_ICE )
    call ICE_Heat_Warnings()

    ! the removals reach the gas as the rate of their store, timed by ICE's steps, or as amounts
    call Removed_Store_Setup( ICE_domain, timed = handRates .and. chemICE%active )
    removed(:)%asRate = handRates

  contains

    !> Warn_Heats on ICE's materials: each at its boiling temperature or its T-ign, its generated mass at that
    !  temperature in the family that receives it.
    subroutine ICE_Heat_Warnings ()
      use ICE_Config_Types_m, only: COMB_BECKSTEAD
      use hydraMI2_Chemistry, only: Warn_Heats
      real(R8) :: Thot(nm), hhot(nm), hPhot(nm)
      integer  :: mp
      do m = 1, nm
        associate ( mat => ICE_condensed(m), c => chemICE%mat(m) )
        Thot(m) = T_datum_ref
        if (mat%evapSelect > 0) Thot(m) = mat%Tboil
        if (mat%combSelect == COMB_BECKSTEAD) Thot(m) = mat%Tign
        hhot(m)  = ICE_Energy( m, Thot(m) )
        hPhot(m) = c%process%hProduct
        if (c%process%generates) then
          mp = findloc([(trim(adjustl(ICE_condensed(gs)%name)) == trim(c%process%product), gs = 1, nm)], .true., 1)
          if (mp > 0) hPhot(m) = hPhot(m) + ICE_Energy( mp, Thot(m) ) - ICE_Energy( mp, T_datum_ref )
        endif
        end associate
      enddo
      call Warn_Heats( IS_ICE, .not. ICE_condensed(:)%use_lv, ICE_condensed(:)%combSelect == COMB_BECKSTEAD, &
                       ICE_condensed(:)%qComb, Thot, eref, hhot, hPhot )
    end subroutine ICE_Heat_Warnings

  end subroutine Setup_ICE_Coupling


  !> ICE's energy of material m at T on its own datum: its table's, or cp*T.
  real(R8) function ICE_Energy ( m, T )
    use ICE_Config_Types_m, only: ICE_condensed => obj_condensed
    use ICE_Lib_Properties, only: mat_e, mat_cp_const
    implicit none
    integer,  intent(in) :: m
    real(R8), intent(in) :: T

    if ( ICE_condensed(m)%cs_varies ) then
      ICE_Energy = mat_e( ICE_condensed(m), T )
    else
      ICE_Energy = mat_cp_const( ICE_condensed(m) ) * T
    endif

  end function ICE_Energy


  !> The channels of ICE's removals, one per family (a restart may have opened them first): each store, and when timed
  !  its time and rate too.
  subroutine Removed_Store_Setup ( ICE_domain, timed )
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Global_m,         only: ngroups
    use hydraMI2_Channels,    only: Open_Store
    implicit none
    type(ICE_domain_type), intent(in) :: ICE_domain
    logical,               intent(in) :: timed
    integer :: b, g, dims(3, ICE_domain%nb)

    if (.not. allocated(removed)) then
      allocate(removed(ngroups))
      do g = 1, ngroups
        removed(g)%name = 'ice-removed'
        removed(g)%from = g
      enddo
    endif
    do b = 1, ICE_domain%nb
      dims(:,b) = ICE_domain%blk(b)%dim(1:3)
    enddo
    do g = 1, ngroups
      call Open_Store( removed(g), dims, 6, timed=timed, rated=timed )
    enddo

  end subroutine Removed_Store_Setup


  !> The removals' channels are timed (their rates kept by the coupler).
  logical function Removals_Timed ()
    implicit none

    Removals_Timed = .false.
    if (.not. allocated(removed)) return
    if (size(removed) == 0) return
    if (.not. allocated(removed(1)%blk)) return
    Removals_Timed = allocated(removed(1)%blk(1)%r)

  end function Removals_Timed


  !> IGLOO's side of the coupler, after IGLOO%setup: the family -> material map, the chemistry of IGLOO's materials
  !  (what each carries, and the carried material it hands the gas at burnout), the mass they generate in ICE, the
  !  datum offsets, the under-relaxation store (allocated whether or not relaxation is on).
  subroutine Setup_IGLOO_Coupling ( MOSE_domain, IGLOO )
    use MOSE_Advanced_Types_m,  only: MOSE_domain_type
    use MOSE_Global_m,          only: nprim
    use IGLOO_module,           only: obj_IGLOO
    use IGLOO_variables,        only: nfam, IGLOO_phase_prefix
    use hydraMI2_Chemistry,     only: chemIGLOO, IS_IGLOO, T_datum_ref, Load_Chemistry, Set_Datum_Offsets, &
                                      Report_Chemistry
    use hydraMI2_Fractions,     only: Setup_Fractions_IGLOO
    implicit none
    type(MOSE_domain_type), intent(in)    :: MOSE_domain
    type(obj_IGLOO),        intent(inout) :: IGLOO
    character(len=64), allocatable :: names(:)
    logical,           allocatable :: carries(:), released(:), burns(:)
    real(R8),          allocatable :: href(:), Lv(:), hcar(:)
    integer  :: b, m, g, fam, nm
    real(R8) :: yield

    ! family -> material, from the famID IGLOO%setup assigned
    if (allocated(famMatID)) deallocate(famMatID)
    allocate(famMatID(1:max(nfam,1)))
    famMatID = 1
    do m = 1, size(IGLOO%material)
      do g = 1, IGLOO%material(m)%ngroups
        fam = IGLOO%material(m)%group(g)%famID
        if (fam >= 1 .and. fam <= nfam) famMatID(fam) = m
      enddo
    enddo

    ! per material: its name, what it carries and hands the gas, its enthalpy at T_ref on the datum of its table, its
    ! latent heat, and the enthalpy of the material it carries at T_ref
    nm = size(IGLOO%material)
    allocate(names(nm), carries(nm), released(nm), burns(nm), href(nm), Lv(nm), hcar(nm))
    released = .false.
    do m = 1, nm
      associate ( mat => IGLOO%material(m) )
        names(m)   = mat%matName
        carries(m) = mat%carryShare > 0._R8 .or. mat%carryLaw > 0
        ! a drop that keeps all it forms (share = 1) burns through its carry reaction alone
        burns(m)   = mat%combSelect > 0 .and. .not. (mat%carryShare >= 1._R8 .and. mat%carryLaw == 0)
        if ( carries(m) .and. .not. mat%resOn ) released(mat%carriedID) = .true.
        if ( mat%cpVariable ) then
          href(m) = Table_Enthalpy( mat%hTab, lbound(mat%hTab,1), T_datum_ref )
        else
          href(m) = mat%cp * T_datum_ref + mat%hOff
        endif
        Lv(m)   = mat%Lv
        hcar(m) = mat%cpCar * T_datum_ref + mat%hOffCar
      end associate
    enddo
    call Load_Chemistry( IS_IGLOO, IGLOO_phase_prefix, names, IGLOO%material(:)%evapSelect > 0, &
                         burns, carries, released )
    call Set_Datum_Offsets( IS_IGLOO, href, Lv, hcar )

    ! the yield IGLOO's carry law holds is the one of the carry record
    do m = 1, nm
      if ( .not. carries(m) ) cycle
      yield = IGLOO%material(m)%carryYield
      ! 1e-7: one formula with two tables of atomic weights that differ in their last digit stays within it
      if ( abs(chemIGLOO%mat(m)%carry%nuProduct - yield) > 1.e-7_R8*yield ) then
        write(*,'(A,ES15.7,A,ES15.7,A)') E_//'the carry reaction of IGLOO material '//trim(names(m))//' forms ', &
          chemIGLOO%mat(m)%carry%nuProduct, ' kg per kg, and IGLOO has yield = ', yield, &
          ': run ATLAS GPB again'
        error stop 1
      endif
    enddo

    call Setup_IGLOO_Gen( MOSE_domain, IGLOO, names )
    call Report_Chemistry( IS_IGLOO )
    call IGLOO_Heat_Warnings()
    ! what each material reads of the gas around its parcels, from the species of IGLOO's gas blocks
    call Setup_Fractions_IGLOO( IGLOO )

    if (allocated(oldResidual)) deallocate(oldResidual)
    allocate(oldResidual(1:size(MOSE_domain%blk)))
    do b = 1, size(oldResidual)
      allocate(oldResidual(b)%res(1:nprim, 1:MOSE_domain%blk(b)%dim(1), 1:MOSE_domain%blk(b)%dim(2), &
                                         1:MOSE_domain%blk(b)%dim(3)), source=0._R8)
    enddo

  contains

    !> Warn_Heats on IGLOO's materials: each at its boiling temperature or its T-ign, the material it carries at that
    !  temperature on its constant cp.
    subroutine IGLOO_Heat_Warnings ()
      use IGLOO_Lib_Evaporation,   only: COMB_BECKSTEAD
      use ICE_Config_Types_m,      only: ICE_condensed => obj_condensed
      use hydraMI2_Config_Types_m, only: hydra_MI2_obj
      use hydraMI2_Chemistry,      only: Warn_Heats
      real(R8) :: Thot(nm), hhot(nm), hPhot(nm)
      integer  :: mp
      do m = 1, nm
        associate ( mat => IGLOO%material(m), c => chemIGLOO%mat(m) )
        Thot(m) = T_datum_ref
        if (mat%evapSelect > 0) Thot(m) = mat%Tboil
        if (mat%combSelect == COMB_BECKSTEAD) Thot(m) = mat%Tign
        if ( mat%cpVariable ) then
          hhot(m) = Table_Enthalpy( mat%hTab, lbound(mat%hTab,1), Thot(m) )
        else
          hhot(m) = mat%cp * Thot(m) + mat%hOff
        endif
        hPhot(m) = c%process%hProduct
        if (.not. c%process%on .and. c%carry%on) hPhot(m) = c%carry%hProduct + mat%cpCar*(Thot(m) - T_datum_ref)
        ! a generated mass at Thot on ICE's heat capacity, in the family that receives it
        if (c%process%generates .and. hydra_MI2_obj%run_ICE) then
          mp = findloc([(trim(adjustl(ICE_condensed(g)%name)) == trim(c%process%product), g = 1, size(ICE_condensed))], &
                       .true., 1)
          if (mp > 0) hPhot(m) = hPhot(m) + ICE_Energy( mp, Thot(m) ) - ICE_Energy( mp, T_datum_ref )
        endif
        end associate
      enddo
      call Warn_Heats( IS_IGLOO, .not. IGLOO%material(:)%LvVariable, IGLOO%material(:)%combSelect == COMB_BECKSTEAD, &
                       IGLOO%material(:)%qComb, Thot, href, hhot, hPhot )
    end subroutine IGLOO_Heat_Warnings

    !> IGLOO's enthalpy table ht(lb:), indexed by the temperature in K, interpolated linearly at T (clamped to its
    !  range).
    real(R8) function Table_Enthalpy ( ht, lb, T )
      integer,  intent(in) :: lb
      real(R8), intent(in) :: ht(lb:), T
      integer :: it
      it = max(lbound(ht,1), min(int(T), ubound(ht,1)-1))
      Table_Enthalpy = ht(it) + (ht(it+1)-ht(it))*(T - real(it,R8))
    end function Table_Enthalpy

  end subroutine Setup_IGLOO_Coupling


  !> The generation channels of IGLOO's materials: a process record whose product is born in an ICE phase, and the
  !  release record of a carried material handed at burnout that names one. ICE runs and holds the family, the
  !  coupling is not relaxed, the material gives d-gen, and IGLOO tracks the state its processed mass leaves at.
  subroutine Setup_IGLOO_Gen ( MOSE_domain, IGLOO, names )
    use MOSE_Advanced_Types_m,   only: MOSE_domain_type
    use IGLOO_module,            only: obj_IGLOO
    use IGLOO_Mod_Exchange,      only: gen_diameter, track_processed
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use hydraMI2_Channels,       only: Open_Store
    use hydraMI2_Chemistry,      only: chemIGLOO, record_t
    implicit none
    type(MOSE_domain_type), intent(in)    :: MOSE_domain
    type(obj_IGLOO),        intent(inout) :: IGLOO
    character(len=*),       intent(in)    :: names(:)
    type(channel_t), allocatable :: found(:)
    type(record_t) :: rec
    character(len=:), allocatable :: who, why
    real(R8) :: dh
    integer  :: m, n, gs, b, c, nc, dims(3, size(MOSE_domain%blk))

    allocate(found(2*size(names)))
    nc = 0
    do m = 1, size(names)
      who = 'IGLOO material '//trim(names(m))
      do n = GEN_OF_PROCESS, GEN_OF_RELEASE
        if ( n == GEN_OF_PROCESS ) then
          rec = chemIGLOO%mat(m)%process
        elseif ( chemIGLOO%mat(m)%carry%on .and. .not. IGLOO%material(m)%resOn ) then
          rec = chemIGLOO%mat(IGLOO%material(m)%carriedID)%release
        else
          cycle
        endif
        if ( .not. rec%generates ) cycle
        if ( .not. hydra_MI2_obj%run_ICE ) then
          write(*,'(A)') E_//who//' generates '//trim(rec%product)//', born in ICE, and ICE is not run'
          error stop 1
        endif
        if ( hydra_MI2_obj%relaxation ) then
          write(*,'(A)') E_//who//' generates '//trim(rec%product)//': relaxation = true blends two coupling '// &
            'steps of the gas''s share, and the generated mass is not blended; set relaxation = false'
          error stop 1
        endif
        if ( .not. gen_diameter(IGLOO, m) > 0._R8 ) then
          write(*,'(A)') E_//who//' generates '//trim(rec%product)//' and its combustion row gives no d-gen, the '// &
            'diameter each generated drop is born with'
          error stop 1
        endif
        call track_processed( IGLOO, m, why )
        if ( len(why) > 0 ) then
          write(*,'(A)') E_//who//' generates '//trim(rec%product)//': '//why
          error stop 1
        endif
        call Gen_Family( who, rec%product, rec%phase, rec%hProduct, gs, dh )
        nc = nc + 1
        found(nc)%name    = 'igloo-gen'
        found(nc)%from    = m
        found(nc)%to      = gs
        found(nc)%trigger = n
        found(nc)%nu      = rec%nuProduct
        found(nc)%dh      = dh
        found(nc)%d       = gen_diameter(IGLOO, m)
        found(nc)%asRate  = handRates
        write(*,'(A,I0,A,ES15.7,A,ES12.4,A)') ' [MI2] '//who//' generates '//trim(rec%product)// &
          trim(merge('                        ', ' from what it carries   ', n == GEN_OF_PROCESS))//' (ICE family ', &
          gs, '): ', rec%nuProduct, ' kg per kg, d-gen ', found(nc)%d, ' m'
      enddo
    enddo
    allocate(gen(nc))
    do c = 1, nc
      gen(c) = found(c)
    enddo
    genIGOn = nc > 0
    ! each channel's store: what a MOSE block's iterations make (mass, momentum (3), energy, number)
    do b = 1, size(MOSE_domain%blk)
      dims(:,b) = MOSE_domain%blk(b)%dim(1:3)
    enddo
    do c = 1, size(gen)
      call Open_Store( gen(c), dims, 6, timed=.false., rated=.false. )
    enddo
    if ( genIGOn .and. handRates ) &
      write(*,'(A)') ' [MI2] IGLOO''s generated mass reaches ICE as rates: births over ICE''s own steps'
    if ( genIGOn .and. .not. handRates ) &
      write(*,'(A)') ' [MI2] IGLOO''s generated mass reaches ICE as amounts: what each MOSE block made, after the block'

  end subroutine Setup_IGLOO_Gen


  !> The ICE family a generated mass of material `product` is born in (ICE's birth_family: one family, MK, inert) and
  !  the generated material's datum offset there: its formation enthalpy hProduct less ICE's energy of it at T_ref.
  !  phase: the ICE phase the record names.
  subroutine Gen_Family ( owner, product, phase, hProduct, gs, dh )
    use ICE_Global_m,       only: ICE_phase_prefix, mat_of
    use ICE_Mod_Exchange,   only: birth_family
    use hydraMI2_Chemistry, only: T_datum_ref
    implicit none
    character(len=*), intent(in)  :: owner, product, phase
    real(R8),         intent(in)  :: hProduct
    integer,          intent(out) :: gs
    real(R8),         intent(out) :: dh
    character(len=:), allocatable :: why

    if ( trim(phase) /= trim(ICE_phase_prefix) ) then
      write(*,'(A)') E_//'the mass '//owner//' generates is born in the phase of INPUT/'//trim(phase)// &
        'phase.txt, and ICE runs that of INPUT/'//trim(ICE_phase_prefix)//'phase.txt: run ATLAS GPB again'
      error stop 1
    endif
    gs = birth_family( product, why )
    if ( gs == 0 ) then
      write(*,'(A)') E_//'the mass '//owner//' generates cannot be born in ICE: '//why
      error stop 1
    endif
    dh = hProduct - ICE_Energy( mat_of(gs), T_datum_ref )

  end subroutine Gen_Family


  !> Select IGLOO's coupling mode for cycle n_cycle: IGLOO-coupling = euler -> Eulerian (eulSwitch), sources -> source (srcSwitch).
  !  On the last cycle that runs IGLOO both switches are on for the writeout.
  subroutine Set_IGLOO_Switches ( IGLOO, n_cycle, eulerian )
    use IGLOO_module,            only: obj_IGLOO
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj, IGLOO_NONE, IGLOO_EULER
    implicit none
    type(obj_IGLOO), intent(inout) :: IGLOO
    integer,         intent(in)    :: n_cycle
    logical,         intent(out)   :: eulerian
    logical :: last

    eulerian        = hydra_MI2_obj%IGLOO_coupling(n_cycle) == IGLOO_EULER
    last            = all( hydra_MI2_obj%IGLOO_coupling(n_cycle+1:) == IGLOO_NONE )
    IGLOO%eulSwitch = eulerian .or. last
    IGLOO%srcSwitch = .not. eulerian .or. last

  end subroutine Set_IGLOO_Switches


  !> The cells the coupler counts on a cut-overlap mesh, once, after MOSE's set-up: cutVol and the counts of the
  !  set-up's notice, from MOSE's cut cells (cut_class, Cut_Holder, Cut_Group_Volume; MOSE allocates cut_class only on
  !  such a mesh). A cell stands for itself, or for the merged pair MOSE holds on it (the pair's volume), or for nothing:
  !  the pair's other cell and a retired cell (Cut_Holder gives block 0). Without a cut nothing is built.
  subroutine Setup_Cut_Map ( MOSE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Lib_Cut,          only: Cut_Holder, Cut_Group_Volume
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type :: flags_t
      logical, allocatable :: f(:,:,:)
    end type flags_t
    type(flags_t), allocatable :: inPair(:)
    integer :: b, i, j, k, h(4), n(3)

    if ( .not. MOSE_domain%cut%active ) return
    cutOn = .true.
    allocate(cutVol(size(MOSE_domain%blk)), inPair(size(MOSE_domain%blk)))
    do b = 1, size(MOSE_domain%blk)
      n = MOSE_domain%blk(b)%dim(1:3)
      allocate(cutVol(b)%v(n(1),n(2),n(3)), source = 0._R8)
      allocate(inPair(b)%f(n(1),n(2),n(3)), source = .false.)
    enddo
    ! a cell stands for itself or for its pair at the cell MOSE holds the pair on (the holder); the pair's other cell,
    ! and a retired cell, for nothing
    do b = 1, size(MOSE_domain%blk)
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        call Cut_Holder( MOSE_domain, b, i, j, k, h(1), h(2), h(3), h(4) )
        if ( h(1) == 0 ) cycle
        if ( any(h /= [b, i, j, k]) ) then
          inPair(b)%f(i,j,k) = .true.
          inPair(h(1))%f(h(2),h(3),h(4)) = .true.
          cycle
        endif
        cutVol(b)%v(i,j,k) = Cut_Group_Volume( MOSE_domain, b, i, j, k )
      enddo; enddo; enddo
    enddo
    ! the set-up's notice: cut cells, those of them in a pair, retired cells, the volume the coupler's cells hold
    nCutCells = 0; nCutMerged = 0; nCutRetired = 0; cutVolume = 0._R8
    do b = 1, size(MOSE_domain%blk)
      if ( .not. allocated(MOSE_domain%blk(b)%cut_class) ) then
        cutVolume = cutVolume + sum(cutVol(b)%v)
        cycle
      endif
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        select case ( int(MOSE_domain%blk(b)%cut_class(i,j,k)) )
        case (1)
          nCutCells = nCutCells + 1
          if ( inPair(b)%f(i,j,k) ) nCutMerged = nCutMerged + 1
        case (2)
          nCutRetired = nCutRetired + 1
        end select
        cutVolume = cutVolume + cutVol(b)%v(i,j,k)
      enddo; enddo; enddo
    enddo

  end subroutine Setup_Cut_Map


  !> After ICE's set-up: ICE holds MOSE's cut-overlap cells, each solver having read its own phase's cut file. Cell by
  !  cell over the interior cells, ICE's class (0 active, 1 cut, 2 retired) is MOSE's and the cell that holds it is the
  !  same (itself; the holder of its merged pair; none for a retired cell); at the holder of a pair and at a cut cell in
  !  no pair, the volume ICE refers its amounts to is MOSE's to 1e-12 of the larger of the two and of MOSE's vol of the
  !  cell. Without a cut on MOSE's side every class of ICE is 0. Stops at the first difference.
  subroutine Check_Cut_Agreement ( MOSE_domain, ICE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Lib_Cut,          only: Cut_Holder, Cut_Group_Volume
    use ICE_Advanced_Types_m,  only: ICE_domain_type
    use ICE_Global_m,          only: ICE_phase_prefix
    use ICE_Mod_Exchange,      only: cut_class, holder_of, cell_volume
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(ICE_domain_type),  intent(in) :: ICE_domain
    integer  :: b, i, j, k, cm, ci, hm(4), hi(4)
    real(R8) :: vm, vi
    character(len=64) :: a, c

    do b = 1, size(MOSE_domain%blk)
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        cm = 0
        if ( cutOn ) then
          if ( allocated(MOSE_domain%blk(b)%cut_class) ) cm = int(MOSE_domain%blk(b)%cut_class(i,j,k))
        endif
        ci = cut_class( ICE_domain%blk(b), i, j, k )
        if ( ci /= cm ) then
          write(a,'(I0)') cm; write(c,'(I0)') ci
          call Differ( 'class', a, c )
        endif
        if ( .not. cutOn ) cycle
        call Cut_Holder( MOSE_domain, b, i, j, k, hm(1), hm(2), hm(3), hm(4) )
        ! ICE's holder lies in the cell's block; none for a retired cell
        call holder_of( ICE_domain%blk(b), i, j, k, hi(2), hi(3), hi(4) )
        hi(1) = b
        if ( all(hi(2:4) == 0) ) hi(1) = 0
        if ( any(hm /= hi) ) then
          write(a,'(I0,3(1X,I0))') hm; write(c,'(I0,3(1X,I0))') hi
          call Differ( 'holder', a, c )
        endif
        ! the volumes: at the holder of a pair, and at a cut cell in no pair
        if ( any(hm /= [b, i, j, k]) ) cycle
        if ( .not. allocated(MOSE_domain%blk(b)%cut_group) ) cycle
        if ( MOSE_domain%blk(b)%cut_group(i,j,k) == 0 .and. cm /= 1 ) cycle
        vm = Cut_Group_Volume( MOSE_domain, b, i, j, k )
        vi = cell_volume( ICE_domain%blk(b), i, j, k )
        if ( abs(vm - vi) > 1.e-12_R8*max(abs(vm), abs(vi), MOSE_domain%blk(b)%vol(i,j,k)) ) then
          write(a,'(ES24.16)') vm; write(c,'(ES24.16)') vi
          call Differ( 'volume', adjustl(a), adjustl(c) )
        endif
      enddo; enddo; enddo
    enddo

  contains

    subroutine Differ ( what, mose, ice )
      character(len=*), intent(in) :: what, mose, ice
      call Cut_Differ( 'ICE', ICE_phase_prefix, b, i, j, k, what, mose, ice )
    end subroutine Differ

  end subroutine Check_Cut_Agreement


  !> After IGLOO's set-up: IGLOO holds MOSE's cut-overlap cells, each solver having read its own phase's cut file. Cell
  !  by cell over the interior cells, IGLOO's class (0 untouched, 1 cut, 2 retired) is MOSE's and the cell holding its
  !  data is the same (owner_of: itself, the holder of its merged pair, none for a retired cell); at the holder of a
  !  pair and at a cut cell in no pair, the volume IGLOO refers its data to (group_volume) is MOSE's to 1e-12 of the
  !  larger of the two and of MOSE's vol of the cell. Without a cut on MOSE's side every class of IGLOO is 0. Stops at
  !  the first difference.
  subroutine Check_Cut_Agreement_IGLOO ( MOSE_domain, IGLOO )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Lib_Cut,          only: Cut_Holder, Cut_Group_Volume
    use IGLOO_module,          only: obj_IGLOO
    use IGLOO_variables,       only: IGLOO_phase_prefix
    use IGLOO_Mod_Exchange,    only: owner_of, cut_class, group_volume
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(obj_IGLOO),        intent(in) :: IGLOO
    integer  :: b, i, j, k, cm, ci, hm(4), hi(4)
    real(R8) :: vm, vi
    character(len=64) :: a, c

    do b = 1, size(MOSE_domain%blk)
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        cm = 0
        if ( cutOn ) then
          if ( allocated(MOSE_domain%blk(b)%cut_class) ) cm = int(MOSE_domain%blk(b)%cut_class(i,j,k))
        endif
        ci = cut_class( IGLOO, b, i, j, k )
        if ( ci /= cm ) then
          write(a,'(I0)') cm; write(c,'(I0)') ci
          call Differ( 'class', a, c )
        endif
        if ( .not. cutOn ) cycle
        call Cut_Holder( MOSE_domain, b, i, j, k, hm(1), hm(2), hm(3), hm(4) )
        hi = owner_of( IGLOO, b, i, j, k )
        if ( any(hm /= hi) ) then
          write(a,'(I0,3(1X,I0))') hm; write(c,'(I0,3(1X,I0))') hi
          call Differ( 'holder', a, c )
        endif
        ! the volumes: at the holder of a pair, and at a cut cell in no pair
        if ( any(hm /= [b, i, j, k]) ) cycle
        if ( .not. allocated(MOSE_domain%blk(b)%cut_group) ) cycle
        if ( MOSE_domain%blk(b)%cut_group(i,j,k) == 0 .and. cm /= 1 ) cycle
        vm = Cut_Group_Volume( MOSE_domain, b, i, j, k )
        vi = group_volume( IGLOO, b, i, j, k )
        if ( abs(vm - vi) > 1.e-12_R8*max(abs(vm), abs(vi), MOSE_domain%blk(b)%vol(i,j,k)) ) then
          write(a,'(ES24.16)') vm; write(c,'(ES24.16)') vi
          call Differ( 'volume', adjustl(a), adjustl(c) )
        endif
      enddo; enddo; enddo
    enddo

  contains

    subroutine Differ ( what, mose, igl )
      character(len=*), intent(in) :: what, mose, igl
      call Cut_Differ( 'IGLOO', IGLOO_phase_prefix, b, i, j, k, what, mose, igl )
    end subroutine Differ

  end subroutine Check_Cut_Agreement_IGLOO


  !> The stop of Check_Cut_Agreement and Check_Cut_Agreement_IGLOO: MOSE and solver who (its phase prefix) differ at
  !  cell (i, j, k) of block b in what, MOSE's value mose against the solver's other.
  subroutine Cut_Differ ( who, prefix, b, i, j, k, what, mose, other )
    use MOSE_Global_m, only: MOSE_phase_prefix
    implicit none
    character(len=*), intent(in) :: who, prefix, what, mose, other
    integer,          intent(in) :: b, i, j, k

    write(*,'(A,I0,A,3(1X,I0),A)') E_//'MOSE and '//who//' hold different cut-overlap cells: block ', b, ', cell', &
      i, j, k, ', '//what//' '//trim(mose)//' against '//trim(other)//'. Each solver reads its phase''s cut file '// &
      '(INPUT/'//trim(MOSE_phase_prefix)//'cut.txt, INPUT/'//trim(prefix)//'cut.txt): the phases of one mesh must '// &
      'be cut alike; run ATLAS BCB again on this case'
    error stop 1

  end subroutine Cut_Differ


  ! ---------------------------------------------------------------------------------------------
  ! MOSE -> condensed solvers: the gas state
  ! ---------------------------------------------------------------------------------------------

  !> Derived gas state (rhoi, vel, rho, R, gam, T, mu, kappa) from one MOSE primitive column.
  subroutine Gas_State_From_Prim ( prim, rhoi, vel, rho, R, gam, T, mu, kappa )
    use MOSE_Global_m,           only: nsc, nu, nw, np
    use FLINT_Lib_Thermodynamic, only: EOS, co_rotot_Rtot, f_gamma, co_k_mi_lam_Wilke
    implicit none
    real(R8), intent(in)  :: prim(:)
    real(R8), intent(out) :: rhoi(nsc), vel(3), rho, R, gam, T, mu, kappa

    rhoi = prim(1:nsc)
    vel  = prim(nu:nw)
    call co_rotot_Rtot ( rhoi, rho, R )
    gam = f_gamma ( rhoi, prim(np), rho, R )
    T   = EOS ( prim(np), rho, R )
    call co_k_mi_lam_Wilke ( rhoi, rho, T, mu, kappa )

  end subroutine Gas_State_From_Prim


  !> Build the ORION gas field IGLOO ingests at setup from MOSE's domain: x, y, z, rho(1..nsc),
  !  u, v, w, T, mil, kl, gam, R (import_gas maps varname v to vars(v-3)).
  subroutine Gas_Field_For_IGLOO ( MOSE_domain, MOSE_IOfield, gas_for_igloo )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: nsc
    use Lib_ORION_data,        only: orion_data, copyORION
    implicit none
    type(MOSE_domain_type), intent(in)  :: MOSE_domain
    type(orion_data),       intent(in)  :: MOSE_IOfield
    type(orion_data),       intent(out) :: gas_for_igloo
    integer  :: b, i, j, k, v, nv
    real(R8) :: rhoi(nsc), vel(3), rho, R, gam, T, mu, kappa

    ! start from MOSE's field: mesh, block names and format options
    call copyORION ( MOSE_IOfield, gas_for_igloo )

    nv = nsc + 8   ! rho(1..nsc), u, v, w, T, mil, kl, gam, R

    if (allocated(gas_for_igloo%varnames)) deallocate(gas_for_igloo%varnames)
    allocate(gas_for_igloo%varnames(3+nv))
    gas_for_igloo%varnames(1:3) = [ 'x', 'y', 'z' ]
    do v = 1, nsc
      write(gas_for_igloo%varnames(3+v),'(A,I0,A)') 'rho(', v, ')'
    enddo
    gas_for_igloo%varnames(4+nsc:) = [character(len=3) :: 'u', 'v', 'w', 'T', 'mil', 'kl', 'gam', 'R']

    do b = 1, size(MOSE_domain%blk)
      if (allocated(gas_for_igloo%block(b)%vars)) deallocate(gas_for_igloo%block(b)%vars)
      allocate(gas_for_igloo%block(b)%vars(1:nv, 1:MOSE_domain%blk(b)%dim(1), 1:MOSE_domain%blk(b)%dim(2), &
                                                 1:MOSE_domain%blk(b)%dim(3)))

      !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(SHARED) PRIVATE(rhoi,vel,rho,kappa,mu,R,gam,T,i,j,k)
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        call Gas_State_From_Prim ( MOSE_domain%blk(b)%P(:,i,j,k), rhoi, vel, rho, R, gam, T, mu, kappa )
        gas_for_igloo%block(b)%vars(1:nsc  ,i,j,k) = rhoi
        gas_for_igloo%block(b)%vars(nsc+1: ,i,j,k) = [vel, T, mu, kappa, gam, R]
      enddo ; enddo ; enddo
      !$OMP END PARALLEL DO
    enddo

    write(*,'(A,I0,A,I0,A)') ' [MI2] built gas field for IGLOO: ', nsc, &
      ' species, ', nv, ' variables (rho(i), u, v, w, T, mil, kl, gam, R)'

  end subroutine Gas_Field_For_IGLOO


  !> Push the MOSE gas state (interior only: IGLOO rebuilds its own ghost ring in solve) into IGLOO's gasblock and
  !  re-impose the gas inflow mass flow mdotGas [kg/s] and the gas velocity of the face uGasFace [m/s] on the inlet
  !  faces, every sweep; mdotHanded and nHanded say how much and on how many face records. Opens its own parallel
  !  regions.
  subroutine MOSExIGLOO ( MOSE_domain, IGLOO )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: nsc, gc, MOSE_phase_prefix
    use IGLOO_module,          only: obj_IGLOO
    implicit none
    type(MOSE_domain_type), intent(in)    :: MOSE_domain
    type(obj_IGLOO),        intent(inout) :: IGLOO
    integer  :: b, i, j, k, f, m, n, lower, upper, nSum, noFlow, noFace
    real(R8) :: rhoi(nsc), vel(3), rho, R, gam, T, mu, kappa
    real(R8) :: mSum, mdot

    upper = 0
    mdotHanded = 0._R8
    nHanded    = 0
    do b = 1, size(MOSE_domain%blk)

      associate ( gb => IGLOO%gasblock(b) )
      ! the gasblock, ghost ring included under gas-order = 2, lies within MOSE's ghosted extent
      if ( any(lbound(gb%temperature) < 1-gc) .or. any(ubound(gb%temperature) > MOSE_domain%blk(b)%dim(1:3)+gc) ) then
        write(*,'(A,I0,A)') E_//'IGLOO gasblock ', b, ' extends beyond MOSE''s ghosted range: the two meshes disagree'
        error stop 1
      endif

      !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(SHARED) PRIVATE(rhoi,vel,rho,kappa,mu,R,gam,T,i,j,k)
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        call Gas_State_From_Prim ( MOSE_domain%blk(b)%P(:,i,j,k), rhoi, vel, rho, R, gam, T, mu, kappa )
        gb%density    (1:nsc,i,j,k) = rhoi
        gb%velocity   (1:3  ,i,j,k) = vel
        gb%temperature(      i,j,k) = T
        gb%gam        (      i,j,k) = gam
        gb%R          (      i,j,k) = R
        gb%mil        (      i,j,k) = mu
        gb%kl         (      i,j,k) = kappa
      enddo ; enddo ; enddo
      !$OMP END PARALLEL DO
      end associate

      ! the gas inflow mass flow on the inlet faces (MOSE_domain%bc is flat over blocks and faces, in the order of
      ! MOSE's file); other records carry no mass flow and leave IGLOO's value alone. A solid-propellant grain in its
      ! inflow mode (ATLAS 502, grain-wall = F: a 404 with srm_inflow) hands the gas mass flux MOSE last computed at
      ! the face, bc%g_srm = mdot_ref (p/p_ref)^n at the boundary cell's pressure (its mdot_ref already carries
      ! 1 - krho_tot, ATLAS): IGLOO then injects krho/(1 - krho_tot) times it.
      do f = 1, 6
        lower = upper + 1
        upper = upper + MOSE_domain%n_bf(b,f)
        do i = lower, upper
          if (MOSE_domain%bc(i)%b == b .and. MOSE_domain%bc(i)%f == f) cycle
          write(*,'(A,I0,3A,I0,A,I0,A,I0,A,I0,A)') E_//'record ', i, ' of INPUT/', trim(MOSE_phase_prefix), &
            'bc.txt is of block ', MOSE_domain%bc(i)%b, ' face ', MOSE_domain%bc(i)%f, ' where the coupler expects block ', &
            b, ' face ', f, ': the gas boundary records must be grouped by block, then by face (1 to 6), in that order'
          error stop 1
        enddo
        mSum = 0._R8; nSum = 0; noFlow = 0; noFace = 0
        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,m,n,mdot) REDUCTION(+:mSum,nSum) REDUCTION(max:noFlow,noFace)
        do i = lower, upper
          call IGLOO%geoblock(b)%ijk2fmn ( MOSE_domain%bc(i)%i, MOSE_domain%bc(i)%j, &
                                           MOSE_domain%bc(i)%k, f, m, n )
          if (m<=0 .or. n<=0) cycle
          select case (MOSE_domain%bc(i)%type)
          case (401, 402, 405)             ! mdot is the face mass flow MOSE computes [kg/s] along the solver normal:
            mdot = abs(MOSE_domain%bc(i)%mdot)   ! negative for an inflow on faces 2, 4 and 6
          case (406, 407)
            mdot = MOSE_domain%bc(i)%mdot
          case (403, 404, 420)             ! mdot is the prescribed mass flux [kg/(s m2)], an inflow whatever its sign,
            if (MOSE_domain%bc(i)%srm_inflow) then   ! or for a grain the burn law's at the cell pressure (g_srm >= 0)
              mdot = abs(MOSE_domain%bc(i)%g_srm) * IGLOO%geoblock(b)%face(f)%cell(m,n)%area
            else
              mdot = abs(MOSE_domain%bc(i)%mdot) * IGLOO%geoblock(b)%face(f)%cell(m,n)%area
            end if
          case default                     ! no mass flow in the record: a particle inlet that scales with it (401, or 411,
                                           ! its variant whose field 2 is the acceleration length delta) is refused below
            if (any(IGLOO%geoblock(b)%face(f)%cell(m,n)%bcdef == [401, 411])) noFlow = max(noFlow, i)
            cycle
          end select
          IGLOO%geoblock(b)%face(f)%cell(m,n)%mdotGas = mdot
          ! the gas velocity of the face, the reference of a 401/411 particle inlet (IGLOO initializePart): that of the
          ! face state MOSE's inflow flux last took (bc%u_face; 0 while MOSE holds the face closed, a slip wall). A
          ! 405-407 or 420 record has no such state (a Riemann or characteristic face): a 401/411 there is refused below
          select case (MOSE_domain%bc(i)%type)
          case (401:404)
            IGLOO%geoblock(b)%face(f)%cell(m,n)%uGasFace = MOSE_domain%bc(i)%u_face
          case default
            if (any(IGLOO%geoblock(b)%face(f)%cell(m,n)%bcdef == [401, 411])) noFace = max(noFace, i)
          end select
          mSum = mSum + mdot
          nSum = nSum + 1
        enddo
        !$OMP END PARALLEL DO
        if (noFlow > 0) then
          write(*,'(A,I0,A,I0,A,I0,A)') E_//'block ', b, ' face ', f, ': particles injected in proportion to '// &
            'the gas mass flow (particle BC 401 or 411) on a gas boundary of kind ', MOSE_domain%bc(noFlow)%type, &
            ', whose record holds no mass flow'
          error stop 1
        endif
        if (noFace > 0) then
          write(*,'(A,I0,A,I0,A,I0,A)') E_//'block ', b, ' face ', f, ': particles injected at the gas velocity of '// &
            'the face (particle BC 401 or 411) on a gas boundary of kind ', MOSE_domain%bc(noFace)%type, &
            ', which has no face state of its own (only the inlets 401-404 have one)'
          error stop 1
        endif
        mdotHanded = mdotHanded + mSum
        nHanded    = nHanded + nSum
      enddo

    enddo

  end subroutine MOSExIGLOO


  !> Push the MOSE gas state into ICE (set_gas), interior cells, and what each material reads of it (its vapour, the
  !  oxidiser of its burning). Opens its own parallel regions.
  subroutine MOSExICE ( MOSE_domain, ICE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: nsc
    use ICE_Advanced_Types_m,  only: ICE_domain_type
    use ICE_Mod_Exchange,      only: set_gas
    use hydraMI2_Fractions,    only: Set_ICE_Fractions
    implicit none
    type(MOSE_domain_type), intent(in)    :: MOSE_domain
    type(ICE_domain_type),  intent(inout) :: ICE_domain
    integer  :: b, i, j, k
    real(R8) :: rhoi(nsc), vel(3), rho, R, gam, T, mu, kappa

    do b = 1, size(MOSE_domain%blk)
      !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(SHARED) PRIVATE(rhoi,vel,rho,kappa,mu,R,gam,T,i,j,k)
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        call Gas_State_From_Prim ( MOSE_domain%blk(b)%P(:,i,j,k), rhoi, vel, rho, R, gam, T, mu, kappa )
        call set_gas( ICE_domain%blk(b), i, j, k, rho, vel, T, R, gam, mu, kappa )
      enddo ; enddo ; enddo
      !$OMP END PARALLEL DO
    enddo
    call Set_ICE_Fractions( MOSE_domain, ICE_domain )

  end subroutine MOSExICE


  ! ---------------------------------------------------------------------------------------------
  ! Condensed solvers -> MOSE: the sources, from MOSE's per-RK-stage callback. Inside MOSE's parallel region:
  ! orphaned !$OMP DO only, no ASSOCIATE, and cell kernels that write only their arguments.
  ! ---------------------------------------------------------------------------------------------

  !> Inject IGLOO's reaction on the gas into MOSE's residual (R = R - S), on the level MOSE_domain is: the finest grid
  !  from IGLOO's own fields, a coarser level from those restricted to it (coarse).
  !    source branch : IGLOO_Cell (absolute rates), under the consumed-species floor guard
  !    euler  branch : getSourceTerms is per unit volume (*vol, a coarse cell's sub-cells' volume); momentum and
  !                    energy only
  !  iter of iMax is the MOSE iteration within its block and relCoeff the cycle's under-relaxation coefficient
  !  (1: the source is injected as it is). On a cut-overlap mesh: the cells the coupler counts, each for the volume it
  !  stands for (cutVol), a merged pair's source at its holder.
  subroutine IGLOOxMOSE ( MOSE_domain, IGLOO, eulerian, iter, iMax, relCoeff )
    use MOSE_Advanced_Types_m,  only: MOSE_domain_type
    use MOSE_Global_m,          only: nsc, nu, nw, np, nprim
    use MOSE_Config_Types_m,    only: obj_chemistry
    use IGLOO_module,           only: obj_IGLOO
    use IGLOO_variables,        only: nfam
    use hydraMI2_Chemistry,     only: chemIGLOO
    implicit none
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
    type(obj_IGLOO),        intent(in)    :: IGLOO
    logical,                intent(in)    :: eulerian
    integer,                intent(in)    :: iter, iMax
    real(R8),               intent(in)    :: relCoeff
    logical  :: blend, fine
    integer  :: b, i, j, k, m, nCons
    ! res mirrors blk%R(1:nprim): species 1:nsc, momentum nu:nw, energy np, then soot/passive/RANS (left at zero)
    real(R8) :: res(nprim), sources(4), datum, vE
    real(R8) :: rhoi(nsc), rho, u(3), T, R, gam, kappa, mu, coeff

    call Relaxation_Weight ( iter, iMax, relCoeff, coeff, blend )
    fine = MOSE_domain%mg_level == 1
    nCons = 1
    if (chemIGLOO%active) nCons = max(1, count([(IGLOO_Consumes(m), m = 1, size(chemIGLOO%mat))]))

    ! a cut-overlap mesh (one grid level): the cells the coupler counts, with the volume each stands for. IGLOO holds a
    ! merged pair's absolute rates at its holder (0 at the other member and at a retired cell) and its Eulerian
    ! densities per unit volume of the pair on both members: the pair's source at its holder only
    if (cutOn) then
      do b = 1, size(MOSE_domain%blk)
        !$OMP DO COLLAPSE(3) PRIVATE(res,sources,datum,rhoi,rho,u,T,R,gam,kappa,mu,i,j,k,m,vE)
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          vE = cutVol(b)%v(i,j,k)
          if (vE == 0._R8) cycle
          res = 0._R8
          if (eulerian) then
            call Gas_State_From_Prim ( MOSE_domain%blk(b)%P(:,i,j,k), rhoi, u, rho, R, gam, T, mu, kappa )
            sources = 0._R8
            do m = 1, nfam
              sources = sources + Euler_Source( IGLOO, IGLOO%euler, b, m, i, j, k, [rho,u,T,gam,R,mu,kappa] )
            enddo
            res(nu:nw) = - sources(1:3)
            res(np)    = - sources(4)
            res = res * vE
          else
            ! the guard on what the pair holds of a consumed species
            call IGLOO_Cell ( IGLOO, b, i, j, k, res, datum, MOSE_domain%blk(b)%P(1:nsc,i,j,k), vE,           &
                              MOSE_domain%blk(b)%dtlocal(i,j,k) * obj_chemistry%strangcoeff * real(nCons, R8) )
          endif
          if (blend) then
            if (.not. relaxWhole) res(1:np) = coeff*res(1:np) + (1._R8-coeff)*oldResidual(b)%res(1:np,i,j,k)
            oldResidual(b)%res(:,i,j,k) = res
          endif
          MOSE_domain%blk(b)%R(:,i,j,k) = MOSE_domain%blk(b)%R(:,i,j,k) - res
        enddo ; enddo ; enddo
        !$OMP END DO
      enddo
      if (blend) then
        !$OMP SINGLE
        relaxLive  = .true.
        relaxWhole = .false.
        !$OMP END SINGLE
      endif
      return
    endif

    do b = 1, size(MOSE_domain%blk)

      !$OMP DO COLLAPSE(3) PRIVATE(res,sources,datum,rhoi,rho,u,T,R,gam,kappa,mu,i,j,k,m,vE)
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)

        res = 0._R8
        if (eulerian) then
          call Gas_State_From_Prim ( MOSE_domain%blk(b)%P(:,i,j,k), rhoi, u, rho, R, gam, T, mu, kappa )
          sources = 0._R8
          do m = 1, nfam
            if (fine) then
              sources = sources + Euler_Source( IGLOO, IGLOO%euler, b, m, i, j, k, [rho,u,T,gam,R,mu,kappa] )
            else
              sources = sources + Euler_Source( IGLOO, coarse%eul, b, m, i, j, k, [rho,u,T,gam,R,mu,kappa] )
            endif
          enddo
          res(nu:nw) = - sources(1:3)
          res(np)    = - sources(4)
          vE = MOSE_domain%blk(b)%vol(i,j,k)
          if (.not. fine) vE = coarse%vol(b)%v(i,j,k)
          res = res * vE
        else
          if (fine) then
            ! each material's reaction under the guard, the materials that consume a species sharing the cell
            call IGLOO_Cell ( IGLOO, b, i, j, k, res, datum, MOSE_domain%blk(b)%P(1:nsc,i,j,k),               &
                              MOSE_domain%blk(b)%vol(i,j,k),                                                   &
                              MOSE_domain%blk(b)%dtlocal(i,j,k) * obj_chemistry%strangcoeff * real(nCons, R8) )
          else
            res = coarse%igloo(b)%w(:,i,j,k)
            if (chemIGLOO%active) &
              call Reaction_Guard ( res(1:nsc), MOSE_domain%blk(b)%P(1:nsc,i,j,k), MOSE_domain%blk(b)%vol(i,j,k), &
                                    MOSE_domain%blk(b)%dtlocal(i,j,k) * obj_chemistry%strangcoeff )
          endif
        endif

        if (blend) then
          if (.not. relaxWhole) res(1:np) = coeff*res(1:np) + (1._R8-coeff)*oldResidual(b)%res(1:np,i,j,k)
          oldResidual(b)%res(:,i,j,k) = res
        endif

        MOSE_domain%blk(b)%R(:,i,j,k) = MOSE_domain%blk(b)%R(:,i,j,k) - res

      enddo ; enddo ; enddo
      !$OMP END DO

    enddo

    ! the store now holds the source the gas received, and a restart's whole take is made (every thread of MOSE's
    ! region is here with the same blend: one writes, the others wait)
    if (blend) then
      !$OMP SINGLE
      relaxLive  = .true.
      relaxWhole = .false.
      !$OMP END SINGLE
    endif

  contains

    !> IGLOO material m consumes a gas species through one of its records.
    logical function IGLOO_Consumes ( m )
      integer, intent(in) :: m
      IGLOO_Consumes = .false.
      if (chemIGLOO%mat(m)%process%on) IGLOO_Consumes = any(chemIGLOO%mat(m)%process%nu < 0._R8)
      if (chemIGLOO%mat(m)%carry%on) IGLOO_Consumes = IGLOO_Consumes .or. any(chemIGLOO%mat(m)%carry%nu < 0._R8)
    end function IGLOO_Consumes

  end subroutine IGLOOxMOSE


  !> getSourceTerms of IGLOO family m on the Eulerian fields e(b, m) at cell (i, j, k), with the gas state gas.
  !  Thread-safe.
  function Euler_Source ( IGLOO, e, b, m, i, j, k, gas ) result( s )
    use IGLOO_module, only: obj_IGLOO
    implicit none
    type(obj_IGLOO),      intent(in) :: IGLOO
    type(obj_eulerblock), intent(in) :: e(:,:)
    integer,              intent(in) :: b, m, i, j, k
    real(R8),             intent(in) :: gas(:)
    real(R8) :: s(4)

    s = IGLOO%getSourceTerms( gas, e(b,m)%velocity(:,i,j,k), e(b,m)%temperature(i,j,k), e(b,m)%density(i,j,k), &
                              e(b,m)%np(i,j,k), famMatID(m) )

  end function Euler_Source


  !> Inject ICE's reaction on the gas into MOSE's residual: what each family gives the gas over its last step
  !  (ICE_Cell) and the removals ICE's burn-out made (Removal_Cell: a steady run, the rate of the store; a
  !  time-accurate one, this MOSE iteration's share of it as a rate over its step), under the consumed-species floor
  !  guard, times the cell volume. On a coarser level than the finest grid, the same restricted to it (coarse). On a
  !  cut-overlap mesh the cells the coupler counts, each times the volume it stands for (cutVol): a merged pair at its
  !  holder, whose rate per unit volume is the pair's (within ICE's step its other member holds a copy of it, after the
  !  step 0), and MOSE sums the residuals of the pair's two cells.
  subroutine ICExMOSE ( MOSE_domain, ICE_domain )
    use MOSE_Advanced_Types_m,  only: MOSE_domain_type
    use MOSE_Global_m,          only: nsc, nprim, np
    use MOSE_Config_Types_m,    only: obj_chemistry
    use ICE_Advanced_Types_m,   only: ICE_domain_type
    use ICE_Global_m,           only: ngroups, mat_of
    use ICE_Mod_Exchange,       only: exchange_t, exchange_rate
    use hydraMI2_Chemistry,     only: chemICE
    implicit none
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
    type(ICE_domain_type),  intent(in)    :: ICE_domain
    type(exchange_t) :: x
    integer  :: b, g, i, j, k, imat, nshare
    real(R8) :: r(nprim), datum, dgas, f
    logical  :: mapped, consumes

    ! the families whose material consumes a gas species share what a cell holds of it
    nshare = count([(Consumes_Gas(mat_of(g)), g = 1, ngroups)])

    ! a cut-overlap mesh (one grid level): the cells the coupler counts, with the volume each stands for
    if (cutOn) then
      do b = 1, size(MOSE_domain%blk)
        do g = 1, ngroups
          imat     = mat_of(g)
          mapped   = Converts(imat)
          consumes = Consumes_Gas(imat)
          !$OMP DO COLLAPSE(3) PRIVATE(x,r,i,j,k,datum,dgas,f)
          do k = 1, MOSE_domain%blk(b)%dim(3)
          do j = 1, MOSE_domain%blk(b)%dim(2)
          do i = 1, MOSE_domain%blk(b)%dim(1)
            if (cutVol(b)%v(i,j,k) == 0._R8) cycle
            r = 0._R8
            dgas = 0._R8
            x = exchange_rate( ICE_domain%blk(b), g, i, j, k )
            call ICE_Cell ( imat, mapped, x, r, datum, dgas )
            if (mapped) call Removal_Rate ( g, b, i, j, k, imat, MOSE_domain%blk(b)%dtlocal(i,j,k), r, datum, dgas )
            if (mapped .and. consumes) then
              call Reaction_Guard ( r(1:nsc), MOSE_domain%blk(b)%P(1:nsc,i,j,k), 1._R8,          &
                                    MOSE_domain%blk(b)%dtlocal(i,j,k) * obj_chemistry%strangcoeff * real(nshare, R8), f )
              r(np) = r(np) - (1._R8 - f)*dgas
            endif
            MOSE_domain%blk(b)%R(:,i,j,k) = MOSE_domain%blk(b)%R(:,i,j,k) - r * cutVol(b)%v(i,j,k)
          enddo ; enddo ; enddo
          !$OMP END DO
        enddo
      enddo
      return
    endif

    do b = 1, size(MOSE_domain%blk)
      do g = 1, ngroups

        imat     = mat_of(g)
        mapped   = Converts(imat)
        consumes = Consumes_Gas(imat)

        !$OMP DO COLLAPSE(3) PRIVATE(x,r,i,j,k,datum,dgas,f)
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)

          r = 0._R8
          dgas = 0._R8
          if (MOSE_domain%mg_level /= 1) then
            r = coarse%ice(b,g)%w(:,i,j,k)
          else
            x = exchange_rate( ICE_domain%blk(b), g, i, j, k )
            call ICE_Cell ( imat, mapped, x, r, datum, dgas )
            if (mapped) call Removal_Rate ( g, b, i, j, k, imat, MOSE_domain%blk(b)%dtlocal(i,j,k), r, datum, dgas )
          endif
          if (mapped) then
            ! a consumed species leaves at most this family's share of what the cell holds (per unit volume), and the
            ! energy offset of the species with it (dgas: none on a coarse level, whose residual holds it already)
            if (consumes) then
              call Reaction_Guard ( r(1:nsc), MOSE_domain%blk(b)%P(1:nsc,i,j,k), 1._R8,          &
                                    MOSE_domain%blk(b)%dtlocal(i,j,k) * obj_chemistry%strangcoeff * real(nshare, R8), f )
              r(np) = r(np) - (1._R8 - f)*dgas
            endif
          endif

          MOSE_domain%blk(b)%R(:,i,j,k) = MOSE_domain%blk(b)%R(:,i,j,k) - r * MOSE_domain%blk(b)%vol(i,j,k)

        enddo ; enddo ; enddo
        !$OMP END DO

      enddo
    enddo

  contains

    !> ICE material imat converts and consumes a gas species.
    logical function Consumes_Gas ( imat )
      integer, intent(in) :: imat
      Consumes_Gas = .false.
      if (Converts(imat)) Consumes_Gas = any(chemICE%mat(imat)%process%nu(1:nsc) < 0._R8)
    end function Consumes_Gas

  end subroutine ICExMOSE


  !> What the removals of ICE family g (material imat) hand the gas in cell (b, i, j, k), added to r as Removal_Cell
  !  adds them: under rates, the rate of the store; under amounts, this MOSE iteration's share of it as a rate over its
  !  step dtIter. Thread-safe.
  subroutine Removal_Rate ( g, b, i, j, k, imat, dtIter, r, datum, dgas )
    implicit none
    integer,  intent(in)    :: g, b, i, j, k, imat
    real(R8), intent(in)    :: dtIter
    real(R8), intent(inout) :: r(:), datum
    real(R8), intent(inout), optional :: dgas
    real(R8) :: gr(6)

    if (removed(g)%asRate) then
      if (.not. allocated(removed(g)%blk(b)%r)) return
      gr = removed(g)%blk(b)%r(:,i,j,k)
    elseif (removed(g)%share > 0._R8 .and. dtIter > 0._R8) then
      gr = removed(g)%blk(b)%a(:,i,j,k)*removed(g)%share/dtIter
    else
      return
    endif
    call Removal_Cell ( imat, gr, r, datum, dgas )

  end subroutine Removal_Rate


  !> ICE material imat converts: it has a process record, through which the gas receives its mass.
  logical function Converts ( imat )
    use hydraMI2_Chemistry, only: chemICE
    implicit none
    integer, intent(in) :: imat

    Converts = .false.
    if (allocated(chemICE%mat)) Converts = chemICE%mat(imat)%process%on

  end function Converts


  !> The mass IGLOO material m's parcels consume in a cell (x: its exchange_rate) by each of its records [kg/s]: F(1)
  !  through its process record, F(2) through its carry record (the part that forms what they carry), F(3) the carried
  !  material they hand the gas at burnout, through that material's release record. The parcels lose F(1) + F(2) of
  !  their own material, gain the carried material deposited and lose the one handed, so the net mass the gas gets is
  !  x%mass. Thread-safe.
  pure function Material_Flows ( m, x ) result(F)
    use IGLOO_Mod_Exchange, only: exchange_t
    use hydraMI2_Chemistry, only: chemIGLOO
    implicit none
    integer,          intent(in) :: m
    type(exchange_t), intent(in) :: x
    real(R8) :: F(3)

    F = [x%mass, 0._R8, 0._R8]
    if (.not. chemIGLOO%mat(m)%carry%on) return
    F(2) = x%carried_in/chemIGLOO%mat(m)%carry%nuProduct
    F(1) = x%mass + x%carried_in - x%carried_out - F(2)
    F(3) = x%carried_out

  end function Material_Flows


  !> What IGLOO's parcels hand the gas in geometry cell (b, i, j, k), added to r (the residual's layout) as absolute
  !  rates: the momentum and energy of every parcel (gas_rate); for each material that converts, its gas species
  !  through its records with its datum offsets; less what it generates in ICE, born there. datum: the offsets' part of
  !  the energy. With rhoi, vol and dtStage, each material's species pass the reaction guard (Reaction_Guard).
  !  Thread-safe.
  subroutine IGLOO_Cell ( IGLOO, b, i, j, k, r, datum, rhoi, vol, dtStage )
    use MOSE_Global_m,      only: nu, nw, np
    use IGLOO_module,       only: obj_IGLOO
    use IGLOO_Mod_Exchange, only: exchange_t, exchange_rate, gas_rate
    use hydraMI2_Chemistry, only: chemIGLOO, Gas_Of
    implicit none
    type(obj_IGLOO), intent(in)    :: IGLOO
    integer,         intent(in)    :: b, i, j, k
    real(R8),        intent(inout) :: r(:)
    real(R8),        intent(out)   :: datum
    real(R8),        intent(in), optional :: rhoi(:), vol, dtStage
    type(exchange_t) :: x
    real(R8) :: q(4), F(3), sr(6), rm(size(r)), dg, fsh
    integer  :: m, ic, c

    q = gas_rate( IGLOO, b, i, j, k )
    r(nu:nw) = r(nu:nw) + q(1:3)
    r(np)    = r(np) + q(4)
    datum    = 0._R8
    if (.not. chemIGLOO%active) return

    do m = 1, size(chemIGLOO%mat)
      x = exchange_rate( IGLOO, m, b, i, j, k )
      F = Material_Flows( m, x )
      rm = 0._R8
      call Gas_Of( chemIGLOO%mat(m)%process, F(1), rm )
      call Gas_Of( chemIGLOO%mat(m)%carry,   F(2), rm )
      dg = chemIGLOO%mat(m)%dh*(F(1) + F(2))          ! the offset of the gas species, scaled with them by the guard
      if (chemIGLOO%mat(m)%carry%on) then
        ic = IGLOO%material(m)%carriedID
        call Gas_Of( chemIGLOO%mat(ic)%release, F(3), rm )
        datum = datum - chemIGLOO%mat(m)%carry%dhProduct*(x%carried_in - x%carried_out)
      endif
      fsh = 1._R8
      if (present(dtStage)) call Reaction_Guard( rm(1:size(rhoi)), rhoi, vol, dtStage, fsh )
      datum = datum + fsh*dg
      r = r + rm
    enddo

    ! the mass a material generates is born in its ICE family: it leaves the gas's books
    do c = 1, size(gen)
      call Gen_Packet( gen(c), IGLOO, b, i, j, k, sr )
      r(nu:nw) = r(nu:nw) - sr(2:4)
      r(np)    = r(np) - sr(5)
      datum    = datum - gen(c)%dh*sr(1)
    enddo
    r(np) = r(np) + datum

  end subroutine IGLOO_Cell


  !> What one ICE family gives the gas in a cell, per unit volume (x: its exchange_rate, or a rate of its removals),
  !  into r (the residual's layout): the momentum and energy; for a material that converts (mapped) the mass it loses,
  !  mass + generated, through its process record with its datum offset, less the generated mass's offset (it stays
  !  condensed). datum: the offsets' part of the energy. Thread-safe.
  subroutine ICE_Cell ( imat, mapped, x, r, datum, dgas )
    use MOSE_Global_m,      only: nu, nw, np
    use ICE_Mod_Exchange,   only: exchange_t
    use hydraMI2_Chemistry, only: chemICE, Gas_Of
    implicit none
    integer,          intent(in)    :: imat
    logical,          intent(in)    :: mapped
    type(exchange_t), intent(in)    :: x
    real(R8),         intent(inout) :: r(:)
    real(R8),         intent(out)   :: datum
    real(R8),         intent(inout), optional :: dgas   ! adds the part of datum that goes with the gas species
    real(R8) :: F

    r(nu:nw) = r(nu:nw) + x%momentum
    r(np)    = r(np) + x%energy
    datum    = 0._R8
    if (.not. mapped) return

    F = x%mass + x%generated
    call Gas_Of( chemICE%mat(imat)%process, F, r )
    datum = chemICE%mat(imat)%dh*F - chemICE%mat(imat)%process%dhProduct*x%generated
    r(np) = r(np) + datum
    if (present(dgas)) dgas = dgas + chemICE%mat(imat)%dh*F

  end subroutine ICE_Cell


  !> A rate g of ICE's removals of material imat, per unit volume ([gas mass, momentum (3), energy, generated mass]),
  !  added to r as ICE_Cell adds an exchange, its offsets added to datum too. Thread-safe.
  subroutine Removal_Cell ( imat, g, r, datum, dgas )
    use ICE_Mod_Exchange, only: exchange_t
    implicit none
    integer,  intent(in)    :: imat
    real(R8), intent(in)    :: g(6)
    real(R8), intent(inout) :: r(:), datum
    real(R8), intent(inout), optional :: dgas
    type(exchange_t) :: x
    real(R8) :: d

    x%mass      = g(1)
    x%momentum  = g(2:4)
    x%energy    = g(5)
    x%generated = g(6)
    call ICE_Cell ( imat, .true., x, r, d, dgas )
    datum = datum + d

  end subroutine Removal_Cell


  !> Under-relaxation of IGLOO's source over a MOSE block of iMax iterations: the weight coeff of the new source
  !  against the stored one, and whether to blend at all. relCoeff outside (0,1) is no relaxation. A
  !  single-iteration block blends with relCoeff; a longer one ramps the weight up over its first iMax*(1-relCoeff)
  !  iterations and injects the source as it is afterwards.
  subroutine Relaxation_Weight ( iter, iMax, relCoeff, coeff, blend )
    implicit none
    integer,  intent(in)  :: iter, iMax
    real(R8), intent(in)  :: relCoeff
    real(R8), intent(out) :: coeff
    logical,  intent(out) :: blend
    real(R8), parameter :: toll = 1.e-15_R8

    blend = ( relCoeff > toll .and. relCoeff < (1._R8-toll) )
    if (iter < iMax*(1._R8-relCoeff) .and. blend) then
      coeff = real(iter,R8) / real(iMax,R8)
      coeff = coeff*(1._R8/(1._R8-relCoeff) - exp(-(coeff/relCoeff))**2)
      coeff = max(0._R8, min(1._R8, coeff))
    elseif ((iMax==1) .and. blend) then
      coeff = relCoeff
    else
      coeff = 1._R8
      blend = .false.
    endif

  end subroutine Relaxation_Weight


  !> A restart whose store was not read back: the first blend takes IGLOO's source whole.
  subroutine Relaxation_Take_Whole ()
    implicit none

    relaxWhole = .true.

  end subroutine Relaxation_Take_Whole


  !> Whether the store holds a source the gas received.
  logical function Relaxation_Store_Live ()
    implicit none

    Relaxation_Store_Live = relaxLive

  end function Relaxation_Store_Live


  !> The under-relaxation store to unit u (unformatted stream): blocks, variables, each block's cells; which variables
  !  hold a value other than zero; those variables, block by block.
  subroutine Write_Relaxation_Store ( u )
    use MOSE_Global_m, only: np
    implicit none
    integer, intent(in) :: u
    logical :: has(np)
    integer :: b, v

    do v = 1, np
      has(v) = .false.
      do b = 1, size(oldResidual)
        if ( any( oldResidual(b)%res(v,:,:,:) /= 0._R8 ) ) has(v) = .true.
      enddo
    enddo
    write(u) size(oldResidual), np
    write(u) ( shape(oldResidual(b)%res(1,:,:,:)), b = 1, size(oldResidual) )
    write(u) has
    do v = 1, np
      if (.not. has(v)) cycle
      do b = 1, size(oldResidual)
        write(u) oldResidual(b)%res(v,:,:,:)
      enddo
    enddo

  end subroutine Write_Relaxation_Store


  !> The store read back from unit u, as Write_Relaxation_Store left it. why: empty when read whole and of this
  !  mesh and gas (the store is then live); otherwise what differs, the store left empty.
  subroutine Read_Relaxation_Store ( u, why )
    use MOSE_Global_m, only: np
    implicit none
    integer,                       intent(in)  :: u
    character(len=:), allocatable, intent(out) :: why
    logical, allocatable :: has(:)
    integer, allocatable :: dims(:,:)
    integer :: b, v, nb, nv, err

    why = 'it is not whole'
    read(u, iostat=err) nb, nv
    if (err /= 0) return
    if ( nb /= size(oldResidual) .or. nv /= np ) then
      why = 'it is of another mesh or gas (blocks, variables)'
      return
    endif
    allocate(dims(3,nb), has(nv))
    read(u, iostat=err) dims
    if (err /= 0) return
    do b = 1, nb
      if ( any( dims(:,b) /= shape(oldResidual(b)%res(1,:,:,:)) ) ) then
        why = 'it is of another mesh (the cells of a block)'
        return
      endif
    enddo
    read(u, iostat=err) has
    do v = 1, nv
      if (err /= 0) exit
      if (.not. has(v)) cycle
      do b = 1, nb
        read(u, iostat=err) oldResidual(b)%res(v,:,:,:)
        if (err /= 0) exit
      enddo
    enddo
    if (err /= 0) then
      call Drop_Relaxation_Store()
      return
    endif
    relaxLive = .true.
    why = ''

  end subroutine Read_Relaxation_Store


  !> The store emptied, as a new run has it: what was read of a file that is not whole is not kept.
  subroutine Drop_Relaxation_Store ()
    implicit none
    integer :: b

    do b = 1, size(oldResidual)
      oldResidual(b)%res = 0._R8
    enddo
    relaxLive = .false.

  end subroutine Drop_Relaxation_Store


  !> The reaction guard: the gas species rates of one reaction (rate, per `per`: the cell volume for absolute rates, 1
  !  per unit volume) against what the cell holds (rhoi), over dtStage, the step of this stage MOSE's Newstate applies
  !  (dtlocal*strangcoeff, divided among the sources that share the cell). Where a consumed species would run out, the
  !  whole reaction is scaled by the share f the cell can supply: the gas receives no product of what it did not hold.
  !  Counts the cases in nMassLimited and keeps the largest shortage 1 - f in worstShortage (Check_Shortage stops the
  !  run above shortage-limit), unless the mass missing is below 1e-12 of the cell's gas: a species at MOSE's floor.
  !  share: f, for the caller to scale the energy offset of the same species (the gas gets no heat of what it did not
  !  hold); the condensed side of the reaction (what the drops lost, generated or carry) is the condensed solver's.
  subroutine Reaction_Guard ( rate, rhoi, per, dtStage, share )
    implicit none
    real(R8), intent(inout) :: rate(:)
    real(R8), intent(in)    :: rhoi(:), per, dtStage
    real(R8), intent(out), optional :: share
    real(R8), parameter :: TRACE = 1.e-12_R8   ! a missing mass below it, over the cell's gas density, is round-off
    integer  :: s
    real(R8) :: avail, f, missing

    if (present(share)) share = 1._R8
    if (dtStage <= 0._R8) return
    f = 1._R8; missing = 0._R8
    do s = 1, size(rate)
      if (.not. rate(s) < 0._R8) cycle
      avail = max(rhoi(s), 0._R8) * per / dtStage
      if (-rate(s) > avail) then
        f = min(f, avail/(-rate(s)))
        missing = max(missing, (-rate(s) - avail) * dtStage / per)
      endif
    enddo
    if (present(share)) share = f
    if (f < 1._R8) then
      rate = rate * f
      ! a shortage at the gas's trace level (a species at MOSE's floor) is scaled, not counted
      if (missing > TRACE * sum(max(rhoi, 0._R8))) then
        !$OMP ATOMIC UPDATE
        nMassLimited = nMassLimited + 1
        !$OMP ATOMIC UPDATE
        worstShortage = max(worstShortage, 1._R8 - f)
      endif
    endif

  end subroutine Reaction_Guard


  !> Stops the run when a cell lacked more than shortage-limit of a gas species a reaction consumed: the step burns
  !  more than the gas holds. After each MOSE iteration, outside any parallel region.
  subroutine Check_Shortage ()
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    implicit none

    if (.not. worstShortage > hydra_MI2_obj%shortage_limit) return
    write(*,'(A,ES10.3,A,ES10.3,A)') E_//'a cell lacked ', worstShortage, ' of a gas species a reaction consumes '// &
      '(more than [MI2-Coupling] shortage-limit = ', hydra_MI2_obj%shortage_limit, '): the step burns more than '// &
      'the gas holds. Shorten the step, or raise shortage-limit to accept it'
    error stop 1

  end subroutine Check_Shortage


  ! ---------------------------------------------------------------------------------------------
  ! After a condensed solver's solve, outside any parallel region: what it hands the gas is refused before MOSE
  ! applies it when it is not finite (MOSE's conservative update keeps the old temperature of a cell whose energy
  ! residual is NaN, so such a value would act unseen), or when ICE loses mass no gas species receives.
  ! ---------------------------------------------------------------------------------------------

  !> IGLOO's sources: under the source mode what IGLOO_Cell reads (gas_rate, and every material's exchange_rate when
  !  one converts); under the Eulerian mode the fields it turns into sources (velocity, temperature, density, np).
  subroutine Check_IGLOO_Sources ( MOSE_domain, IGLOO, eulerian )
    use MOSE_Advanced_Types_m,  only: MOSE_domain_type
    use IGLOO_module,           only: obj_IGLOO
    use IGLOO_variables,        only: nfam
    use IGLOO_Mod_Exchange,     only: exchange_t, exchange_rate, gas_rate
    use MOSE_Finite_m,          only: Not_Finite
    use hydraMI2_Chemistry,     only: chemIGLOO
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(obj_IGLOO),        intent(in) :: IGLOO
    logical,                intent(in) :: eulerian
    character(len=*), parameter :: EUL = 'Eulerian field'
    type(exchange_t) :: x
    character(len=32) :: what
    integer :: b, m, i, j, k, n(3)

    do b = 1, size(MOSE_domain%blk)
      n = MOSE_domain%blk(b)%dim(1:3)
      if (eulerian) then
        do m = 1, nfam
          associate ( e => IGLOO%euler(b,m) )
          if (allocated(e%velocity))    call Refuse_4( 'IGLOO', EUL, b, m, 'velocity', 1, e%velocity(:,1:n(1),1:n(2),1:n(3)) )
          if (allocated(e%temperature)) call Refuse_3( 'IGLOO', EUL, b, m, 'temperature', e%temperature(1:n(1),1:n(2),1:n(3)) )
          if (allocated(e%density))     call Refuse_3( 'IGLOO', EUL, b, m, 'density', e%density(1:n(1),1:n(2),1:n(3)) )
          if (allocated(e%np))          call Refuse_3( 'IGLOO', EUL, b, m, 'np', e%np(1:n(1),1:n(2),1:n(3)) )
          end associate
        enddo
        cycle
      endif
      do k = 1, n(3)
      do j = 1, n(2)
      do i = 1, n(1)
        if (any(Not_Finite(gas_rate(IGLOO, b, i, j, k)))) &
          call Refuse_At( 'IGLOO', 'source', b, 0, 'momentum or energy', [i, j, k], 0._R8 )
        if (.not. chemIGLOO%active) cycle
        do m = 1, size(IGLOO%material)
          x = exchange_rate( IGLOO, m, b, i, j, k )
          if (.not. any(Not_Finite([x%mass, x%carried_in, x%carried_out, x%processed, x%u, x%T]))) cycle
          write(what,'(A,I0)') 'mass of material ', m
          call Refuse_At( 'IGLOO', 'source', b, 0, trim(what), [i, j, k], x%mass )
        enddo
      enddo; enddo; enddo
    enddo

  end subroutine Check_IGLOO_Sources


  !> ICE's sources, the slots exchange_rate reads: the momentum source(2:4) and the energy source(nbase-1) of every
  !  family, the mass source(1) of a material that converts. And a family whose material has no reaction in the coupling
  !  file that loses mass: ICExMOSE would not hand that mass to the gas.
  subroutine Check_ICE_Sources ( MOSE_domain, ICE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use ICE_Advanced_Types_m,  only: ICE_domain_type
    use ICE_Global_m,          only: ngroups, nbase, mat_of, ICE_phase_prefix
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(ICE_domain_type),  intent(in) :: ICE_domain
    character(len=16) :: ie
    integer  :: b, g, i, j, k
    real(R8) :: peak

    do g = 1, ngroups
      write(ie,'(A,I0,A)') 'source(', nbase(g)-1, ')'
      peak = 0._R8
      do b = 1, size(MOSE_domain%blk)
        if (.not. allocated(ICE_domain%blk(b)%cond_phase(g)%source)) cycle
        i = MOSE_domain%blk(b)%dim(1); j = MOSE_domain%blk(b)%dim(2); k = MOSE_domain%blk(b)%dim(3)
        associate ( s => ICE_domain%blk(b)%cond_phase(g)%source )
        call Refuse_4( 'ICE', 'source', b, g, 'source', 2, s(2:4,1:i,1:j,1:k) )
        call Refuse_3( 'ICE', 'source', b, g, trim(ie)//', the energy', s(nbase(g)-1,1:i,1:j,1:k) )
        if (Converts(mat_of(g))) then
          call Refuse_3( 'ICE', 'source', b, g, 'source(1), the mass', s(1,1:i,1:j,1:k) )
        else
          peak = max(peak, maxval(abs(s(1,:,:,:))))
        endif
        end associate
      enddo
      if (peak > 0._R8) then
        write(*,'(A,I0,A,I0,3A,ES12.4,A)') E_//'ICE family ', g, ' (material ', mat_of(g), &
          ') loses mass and INPUT/', trim(ICE_phase_prefix), 'coupling.txt has no reaction for its material (peak of '// &
          'cond_phase%source(1) ', peak, ' kg/(m3 s)): the gas would not receive it'
        error stop 1
      endif
    enddo

  end subroutine Check_ICE_Sources


  !> Stop when a(slot, i, j, k), what solver who hands the gas in block b (family or group g; 0: none), holds a value
  !  that is not finite, naming the first one: name(first + slot - 1), its cell, its value.
  subroutine Refuse_4 ( who, kind, b, g, name, first, a )
    use MOSE_Finite_m, only: Not_Finite
    implicit none
    character(len=*), intent(in) :: who, kind, name
    integer,          intent(in) :: b, g, first
    real(R8),         intent(in) :: a(:,:,:,:)
    character(len=64) :: label
    integer :: at(4)

    if (.not. any(Not_Finite(a))) return
    at = findloc(Not_Finite(a), .true.)
    write(label,'(2A,I0,A)') name, '(', first + at(1) - 1, ')'
    call Refuse_At( who, kind, b, g, trim(label), at(2:4), a(at(1),at(2),at(3),at(4)) )

  end subroutine Refuse_4


  !> As Refuse_4, for a field of one value per cell, named label.
  subroutine Refuse_3 ( who, kind, b, g, label, a )
    use MOSE_Finite_m, only: Not_Finite
    implicit none
    character(len=*), intent(in) :: who, kind, label
    integer,          intent(in) :: b, g
    real(R8),         intent(in) :: a(:,:,:)
    integer :: at(3)

    if (.not. any(Not_Finite(a))) return
    at = findloc(Not_Finite(a), .true.)
    call Refuse_At( who, kind, b, g, label, at, a(at(1),at(2),at(3)) )

  end subroutine Refuse_3


  subroutine Refuse_At ( who, kind, b, g, label, ijk, v )
    implicit none
    character(len=*), intent(in) :: who, kind, label
    integer,          intent(in) :: b, g, ijk(3)
    real(R8),         intent(in) :: v
    character(len=16) :: val, gw
    character(len=48) :: cell

    write(val,'(ES12.5)') v
    gw = ''
    if (g > 0) write(gw,'(A,I0)') trim(merge(', group  ', ', family ', who == 'ICE'))//' ', g
    write(cell,'(A,3(1X,I0))') ', cell', ijk
    write(*,'(A,I0,A)') E_//who//' handed a non-finite '//kind//' (block ', b, trim(gw)//trim(cell)//', '//label// &
      ') = '//trim(adjustl(val))
    error stop 1

  end subroutine Refuse_At


  ! ---------------------------------------------------------------------------------------------
  ! What the sources in force hand the gas, summed over the interior cells (for the books and the report). Outside
  ! any parallel region.
  ! ---------------------------------------------------------------------------------------------

  !> IGLOO's source-mode rates, before under-relaxation and the floor guard [per s]. On a cut-overlap mesh over the
  !  cells the coupler counts (IGLOO holds a merged pair's rates at its holder).
  function IGLOO_Handed ( MOSE_domain, IGLOO ) result( h )
    use MOSE_Advanced_Types_m,  only: MOSE_domain_type
    use MOSE_Global_m,          only: nsc, np, nprim
    use IGLOO_module,           only: obj_IGLOO
    use hydraMI2_Chemistry,     only: chemIGLOO
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(obj_IGLOO),        intent(in) :: IGLOO
    type(handed_t) :: h
    real(R8), allocatable :: w(:,:,:,:)
    integer  :: b, i, j, k
    real(R8) :: r(nprim)

    if (chemIGLOO%active) allocate(h%mass(nsc), source=0._R8)
    if (cutOn) then
      do b = 1, size(MOSE_domain%blk)
        if (.not. allocated(IGLOO%source(b)%sourceMom)) cycle
        call Cells( MOSE_domain%blk(b)%dim, w )
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          if (cutVol(b)%v(i,j,k) == 0._R8) cycle
          r = 0._R8
          call IGLOO_Cell( IGLOO, b, i, j, k, r, w(0,i,j,k) )
          w(1:np,i,j,k) = r(1:np)
        enddo; enddo; enddo
        call Add_Cells( h, w )
      enddo
      return
    endif
    do b = 1, size(MOSE_domain%blk)
      if (.not. allocated(IGLOO%source(b)%sourceMom)) cycle
      call Cells( MOSE_domain%blk(b)%dim, w )
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        r = 0._R8
        call IGLOO_Cell( IGLOO, b, i, j, k, r, w(0,i,j,k) )
        w(1:np,i,j,k) = r(1:np)
      enddo; enddo; enddo
      call Add_Cells( h, w )
    enddo

  end function IGLOO_Handed


  !> ICE's sources of every family, as ICExMOSE applies them without the removals and the floor guard [per s]. On a
  !  cut-overlap mesh over the cells the coupler counts, each with the volume it stands for (cutVol).
  function ICE_Handed ( MOSE_domain, ICE_domain ) result( h )
    use MOSE_Advanced_Types_m,  only: MOSE_domain_type
    use MOSE_Global_m,          only: nsc, np, nprim
    use ICE_Advanced_Types_m,   only: ICE_domain_type
    use ICE_Global_m,           only: ngroups, mat_of
    use ICE_Mod_Exchange,       only: exchange_rate
    use hydraMI2_Chemistry,     only: chemICE
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(ICE_domain_type),  intent(in) :: ICE_domain
    type(handed_t) :: h
    real(R8), allocatable :: w(:,:,:,:)
    integer  :: b, g, i, j, k
    real(R8) :: r(nprim), datum, vol

    if (chemICE%active) allocate(h%mass(nsc), source=0._R8)
    if (cutOn) then
      do b = 1, size(MOSE_domain%blk)
        call Cells( MOSE_domain%blk(b)%dim, w )
        do g = 1, ngroups
          do k = 1, MOSE_domain%blk(b)%dim(3)
          do j = 1, MOSE_domain%blk(b)%dim(2)
          do i = 1, MOSE_domain%blk(b)%dim(1)
            vol = cutVol(b)%v(i,j,k)
            if (vol == 0._R8) cycle
            r = 0._R8
            call ICE_Cell( mat_of(g), Converts(mat_of(g)), exchange_rate(ICE_domain%blk(b), g, i, j, k), r, datum )
            w(:,i,j,k) = w(:,i,j,k) + [datum, r(1:np)]*vol
          enddo; enddo; enddo
        enddo
        call Add_Cells( h, w )
      enddo
      return
    endif
    do b = 1, size(MOSE_domain%blk)
      call Cells( MOSE_domain%blk(b)%dim, w )
      do g = 1, ngroups
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          r = 0._R8
          call ICE_Cell( mat_of(g), Converts(mat_of(g)), exchange_rate(ICE_domain%blk(b), g, i, j, k), r, datum )
          vol = MOSE_domain%blk(b)%vol(i,j,k)
          w(:,i,j,k) = w(:,i,j,k) + [datum, r(1:np)]*vol
        enddo; enddo; enddo
      enddo
      call Add_Cells( h, w )
    enddo

  end function ICE_Handed


  !> What the removals' stores times share (1: what they still hold), or (rate) the rates in force, hand the gas:
  !  Removal_Cell times the cell volume (on a cut-overlap mesh, over the cells the coupler counts, each with the volume
  !  it stands for: ICE's burn-out keeps a merged pair's store at its holder, per unit volume of the pair).
  function Removals_Handed ( MOSE_domain, share, rate ) result( h )
    use MOSE_Advanced_Types_m,  only: MOSE_domain_type
    use MOSE_Global_m,          only: nsc, np, nprim
    use ICE_Global_m,           only: ngroups, mat_of
    use hydraMI2_Chemistry,     only: chemICE
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    real(R8),               intent(in) :: share
    logical, optional,      intent(in) :: rate
    type(handed_t) :: h
    real(R8), allocatable :: w(:,:,:,:)
    integer  :: b, g, i, j, k
    real(R8) :: r(nprim), datum, vol, gr(6)
    logical  :: asRate

    if (.not. chemICE%active) return
    asRate = .false.
    if (present(rate)) asRate = rate
    allocate(h%mass(nsc), source=0._R8)
    if (cutOn) then
      do b = 1, size(MOSE_domain%blk)
        call Cells( MOSE_domain%blk(b)%dim, w )
        do g = 1, ngroups
          if (.not. Converts(mat_of(g))) cycle
          do k = 1, MOSE_domain%blk(b)%dim(3)
          do j = 1, MOSE_domain%blk(b)%dim(2)
          do i = 1, MOSE_domain%blk(b)%dim(1)
            vol = cutVol(b)%v(i,j,k)
            if (vol == 0._R8) cycle
            if (asRate) then
              gr = removed(g)%blk(b)%r(:,i,j,k)*vol
            else
              gr = removed(g)%blk(b)%a(:,i,j,k)*share*vol
            endif
            r = 0._R8; datum = 0._R8
            call Removal_Cell( mat_of(g), gr, r, datum )
            w(:,i,j,k) = w(:,i,j,k) + [datum, r(1:np)]
          enddo; enddo; enddo
        enddo
        call Add_Cells( h, w )
      enddo
      return
    endif
    do b = 1, size(MOSE_domain%blk)
      call Cells( MOSE_domain%blk(b)%dim, w )
      do g = 1, ngroups
        if (.not. Converts(mat_of(g))) cycle
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          vol = MOSE_domain%blk(b)%vol(i,j,k)
          if (asRate) then
            gr = removed(g)%blk(b)%r(:,i,j,k)*vol
          else
            gr = removed(g)%blk(b)%a(:,i,j,k)*share*vol
          endif
          r = 0._R8; datum = 0._R8
          call Removal_Cell( mat_of(g), gr, r, datum )
          w(:,i,j,k) = w(:,i,j,k) + [datum, r(1:np)]
        enddo; enddo; enddo
      enddo
      call Add_Cells( h, w )
    enddo

  end function Removals_Handed


  !> w(0:np, cell): what a block's cells hand the gas (0 the datum part, 1:np the residual's layout), allocated to the
  !  block's interior and zero.
  subroutine Cells ( dim, w )
    use MOSE_Global_m, only: np
    implicit none
    integer,               intent(in)    :: dim(:)
    real(R8), allocatable, intent(inout) :: w(:,:,:,:)

    if (allocated(w)) deallocate(w)
    allocate(w(0:np, dim(1), dim(2), dim(3)), source=0._R8)

  end subroutine Cells


  !> h plus the sums of w over the cells (each with SUM, whose accuracy the closed-domain balances rely on).
  subroutine Add_Cells ( h, w )
    use MOSE_Global_m, only: nsc, nu, np
    implicit none
    type(handed_t), intent(inout) :: h
    real(R8),       intent(in)    :: w(0:,:,:,:)
    integer :: s

    if (allocated(h%mass)) then
      do s = 1, nsc
        h%mass(s) = h%mass(s) + sum(w(s,:,:,:))
      enddo
    endif
    do s = 1, 3
      h%mom(s) = h%mom(s) + sum(w(nu+s-1,:,:,:))
    enddo
    h%energy = h%energy + sum(w(np,:,:,:))
    h%datum  = h%datum  + sum(w(0,:,:,:))

  end subroutine Add_Cells


  ! ---------------------------------------------------------------------------------------------
  ! ICE's removals, around a MOSE block. Outside any parallel region.
  ! ---------------------------------------------------------------------------------------------

  !> At a MOSE block's start: how the removals' channels reach the gas over its nIter iterations (ICExMOSE reads
  !  them). Rates: where ICE stepped since the last block, the store over the time it was made in becomes the rate
  !  in force; rm holds the rates' totals. Amounts, once ICE has produced sources (ready): each iteration hands
  !  1/nIter of the store.
  subroutine Open_Removals ( MOSE_domain, ready, nIter, rm, weight )
    use MOSE_Advanced_Types_m,  only: MOSE_domain_type
    use ICE_Global_m,           only: ngroups, mat_of
    use hydraMI2_Channels,      only: Store_To_Rate, Open_Share
    use hydraMI2_Chemistry,     only: chemICE
    implicit none
    type(MOSE_domain_type), intent(in)  :: MOSE_domain
    logical,                intent(in)  :: ready
    integer,                intent(in)  :: nIter
    type(removals_t),       intent(out) :: rm
    real(R8), optional,     intent(in)  :: weight     ! the update's weight of the stage that takes them (Open_Share)
    integer :: g

    if (.not. handRates) then
      if (ready) then
        do g = 1, ngroups
          call Open_Share( removed(g), nIter, weight )
        enddo
      endif
      return
    endif

    rm%asRate = .true.
    if (.not. chemICE%active) return
    do g = 1, ngroups
      if (Converts(mat_of(g))) call Store_To_Rate( removed(g) )
    enddo
    rm%h = Removals_Handed( MOSE_domain, 1._R8, rate=.true. )

  end subroutine Open_Removals


  !> After a MOSE block that made nRun of the iterations Open_Removals shared the stores over (amounts): what they
  !  handed (rm%h), taken out of the stores; the shares closed.
  subroutine Close_Removals ( MOSE_domain, nRun, rm, weight )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use ICE_Global_m,          only: ngroups, mat_of
    use hydraMI2_Channels,     only: Close_Share, Keep
    implicit none
    type(MOSE_domain_type), intent(in)    :: MOSE_domain
    integer,                intent(in)    :: nRun
    type(removals_t),       intent(inout) :: rm
    real(R8), optional,     intent(in)    :: weight   ! as given to Open_Removals
    integer  :: g
    real(R8) :: frac

    ! every family's share was opened alike
    frac = 0._R8
    do g = 1, ngroups
      frac = Close_Share( removed(g), nRun, weight )
    enddo
    if (.not. frac > 0._R8) return
    rm%shared = .true.
    rm%h      = Removals_Handed( MOSE_domain, frac )
    do g = 1, ngroups
      if (Converts(mat_of(g))) call Keep( removed(g), 1._R8 - frac )
    enddo

  end subroutine Close_Removals


  ! ---------------------------------------------------------------------------------------------
  ! ICE's channels, after each of its steps and after its block. Outside any parallel region.
  ! ---------------------------------------------------------------------------------------------

  !> After an ICE iteration: what each family's burn-out removed (take_removed) moved into its channel, and under
  !  rates each converting family's dt added, cell by cell, to the time its store is being made over. A
  !  time-accurate ICE: each family's dt*source, dt*heat, dt*gen_rate and dt added to the block's mean channel.
  subroutine After_ICE_Step ( ICE_domain )
    use ICE_Advanced_Types_m,   only: ICE_domain_type
    implicit none
    type(ICE_domain_type), intent(inout) :: ICE_domain

    call Take_ICE_Removals( ICE_domain )
    call Add_ICE_Means( ICE_domain )

  end subroutine After_ICE_Step


  !> ICE's removals of its step into their stores (removed). A step taken stage by stage with the gas takes them
  !  after ICE's last stage, before the gas's (hydra_MI2, Advance_Stages).
  subroutine Take_ICE_Removals ( ICE_domain )
    use ICE_Advanced_Types_m,   only: ICE_domain_type
    use ICE_Global_m,           only: ngroups, mat_of
    use ICE_Mod_Exchange,       only: exchange_t, take_removed
    use hydraMI2_Channels,      only: Clock
    use hydraMI2_Chemistry,     only: chemICE
    implicit none
    type(ICE_domain_type), intent(inout) :: ICE_domain
    type(exchange_t) :: x
    integer :: b, g, i, j, k

    do b = 1, ICE_domain%nb
      do g = 1, ngroups
        do k = 1, ICE_domain%blk(b)%dim(3)
        do j = 1, ICE_domain%blk(b)%dim(2)
        do i = 1, ICE_domain%blk(b)%dim(1)
          call take_removed( ICE_domain%blk(b), g, i, j, k, x )
          removed(g)%blk(b)%a(:,i,j,k) = removed(g)%blk(b)%a(:,i,j,k) + [x%mass, x%momentum, x%energy, x%generated]
        enddo; enddo; enddo
        if (handRates .and. chemICE%active .and. Converts(mat_of(g))) &
          call Clock( removed(g), b, ICE_domain%blk(b)%cond_phase(g)%dt )
      enddo
    enddo

  end subroutine Take_ICE_Removals


  !> A time-accurate ICE: the rates of its step (source, heat, gen_rate: the step's, once ICE has handed them) added
  !  to its block's means (ICE_Block_Mean).
  subroutine Add_ICE_Means ( ICE_domain )
    use ICE_Advanced_Types_m,   only: ICE_domain_type
    use ICE_Global_m,           only: ngroups
    use ICE_Config_Types_m,     only: ICE_time_scheme => obj_time_scheme
    use hydraMI2_Channels,      only: Open_Store, Clock
    implicit none
    type(ICE_domain_type), intent(inout) :: ICE_domain
    integer :: b, g, i, j, k, ns, dims(3, ICE_domain%nb)

    if (.not. ICE_time_scheme%time_accurate) return
    if (.not. allocated(iceMean)) then
      allocate(iceMean(ngroups))
      do b = 1, ICE_domain%nb
        dims(:,b) = ICE_domain%blk(b)%dim(1:3)
      enddo
      do g = 1, ngroups
        iceMean(g)%name = 'ice-mean'
        iceMean(g)%from = g
        call Open_Store( iceMean(g), dims, size(ICE_domain%blk(1)%cond_phase(g)%source, 1) + 6, timed=.true., &
                         rated=.false. )
      enddo
    endif
    do b = 1, ICE_domain%nb
      do g = 1, ngroups
        ns = size(ICE_domain%blk(b)%cond_phase(g)%source, 1)
        do k = 1, ICE_domain%blk(b)%dim(3)
        do j = 1, ICE_domain%blk(b)%dim(2)
        do i = 1, ICE_domain%blk(b)%dim(1)
          associate (a => iceMean(g)%blk(b)%a, dt => ICE_domain%blk(b)%cond_phase(g)%dt(i,j,k))
            a(1:ns,i,j,k)      = a(1:ns,i,j,k)      + dt*ICE_domain%blk(b)%cond_phase(g)%source(:,i,j,k)
            a(ns+1,i,j,k)      = a(ns+1,i,j,k)      + dt*ICE_domain%blk(b)%cond_phase(g)%heat(i,j,k)
            a(ns+2:ns+6,i,j,k) = a(ns+2:ns+6,i,j,k) + dt*ICE_domain%blk(b)%cond_phase(g)%gen_rate(:,i,j,k)
          end associate
        enddo; enddo; enddo
        call Clock( iceMean(g), b, ICE_domain%blk(b)%cond_phase(g)%dt )
      enddo
    enddo
    meanSteps = meanSteps + 1

  end subroutine Add_ICE_Means


  !> After a time-accurate ICE block: where it made more than one step, each family's source, heat and gen_rate become
  !  the block's rates, its mean channel's store over its time; the channels emptied. (exchange_rate then reads the
  !  block's mean.)
  subroutine ICE_Block_Mean ( ICE_domain )
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Global_m,         only: ngroups
    use hydraMI2_Channels,    only: Empty
    implicit none
    type(ICE_domain_type), intent(inout) :: ICE_domain
    integer  :: b, g, i, j, k, ns
    real(R8) :: t

    if (.not. allocated(iceMean)) return
    do g = 1, ngroups
      if (meanSteps > 1) then
        do b = 1, ICE_domain%nb
          ns = size(ICE_domain%blk(b)%cond_phase(g)%source, 1)
          do k = 1, ICE_domain%blk(b)%dim(3)
          do j = 1, ICE_domain%blk(b)%dim(2)
          do i = 1, ICE_domain%blk(b)%dim(1)
            t = iceMean(g)%blk(b)%t(i,j,k)
            if (.not. t > 0._R8) cycle
            ICE_domain%blk(b)%cond_phase(g)%source(:,i,j,k)   = iceMean(g)%blk(b)%a(1:ns,i,j,k)/t
            ICE_domain%blk(b)%cond_phase(g)%heat(i,j,k)       = iceMean(g)%blk(b)%a(ns+1,i,j,k)/t
            ICE_domain%blk(b)%cond_phase(g)%gen_rate(:,i,j,k) = iceMean(g)%blk(b)%a(ns+2:ns+6,i,j,k)/t
          enddo; enddo; enddo
        enddo
      endif
      call Empty( iceMean(g) )
    enddo
    meanSteps = 0

  end subroutine ICE_Block_Mean


  ! ---------------------------------------------------------------------------------------------
  ! IGLOO's generated mass, from the gas's books to ICE
  ! ---------------------------------------------------------------------------------------------

  !> The mass generation channel ch carries in geometry cell (b, i, j, k), as a rate [per s, the cell's]: ICE's birth
  !  packet (mass, momentum (3), energy on ICE's datum with the kinetic part, number at the channel's d), born with the
  !  velocity and temperature the processed mass of the material left at. nostate: born where IGLOO tracked no state
  !  (at rest, at T_datum_ref). Thread-safe.
  subroutine Gen_Packet ( ch, IGLOO, b, i, j, k, rate, nostate )
    use IGLOO_module,       only: obj_IGLOO
    use IGLOO_Mod_Exchange, only: exchange_t, exchange_rate
    use ICE_Mod_Exchange,   only: birth_packet
    use hydraMI2_Chemistry, only: T_datum_ref
    implicit none
    type(channel_t),   intent(in)  :: ch
    type(obj_IGLOO),   intent(in)  :: IGLOO
    integer,           intent(in)  :: b, i, j, k
    real(R8),          intent(out) :: rate(6)
    logical, optional, intent(out) :: nostate
    type(exchange_t) :: x
    real(R8) :: F(3), md, u(3), T

    rate = 0._R8
    if (present(nostate)) nostate = .false.
    x  = exchange_rate( IGLOO, ch%from, b, i, j, k )
    F  = Material_Flows( ch%from, x )
    md = ch%nu*merge(F(1), F(3), ch%trigger == GEN_OF_PROCESS)
    if (md == 0._R8) return
    if (x%tracked) then
      u = x%u
      T = x%T
    else
      u = 0._R8
      T = T_datum_ref
      if (present(nostate)) nostate = .true.
    endif
    rate = birth_packet( ch%to, md, u, T, ch%d )

  end subroutine Gen_Packet


  !> After a MOSE iteration on the level it stepped: each generation channel's rate times the iteration's dtlocal,
  !  added cell by cell to its store (the gas received the same rates less, over the same step). A cell where a
  !  material's generated mass had no parcel's state counts once. On a coarse level the restricted rates, a coarse
  !  cell's amounts in the store of its first sub-cell (a start on the coarse grids is steady: only totals are read). On
  !  a cut-overlap mesh the cells the coupler counts (IGLOO holds a merged pair's rates at its holder).
  !  Outside any parallel region.
  subroutine IGLOO_Gen_Accumulate ( MOSE_domain, IGLOO )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use IGLOO_module,          only: obj_IGLOO
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(obj_IGLOO),        intent(in) :: IGLOO
    integer  :: b, i, j, k, c, mNoState, f(3)
    real(R8) :: sr(6), dt
    logical  :: nostate

    if (MOSE_domain%mg_level > 1) then
      do b = 1, size(MOSE_domain%blk)
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          f  = ([i, j, k] - 1)*coarse%ratio(:,b) + 1
          dt = MOSE_domain%blk(b)%dtlocal(i,j,k)
          nGenNoState = nGenNoState + nint(coarse%genNoState(b)%v(i,j,k))
          do c = 1, size(gen)
            if (coarse%gen(b,c)%w(1,i,j,k) == 0._R8) cycle
            gen(c)%blk(b)%a(:,f(1),f(2),f(3)) = gen(c)%blk(b)%a(:,f(1),f(2),f(3)) + coarse%gen(b,c)%w(:,i,j,k)*dt
          enddo
        enddo; enddo; enddo
      enddo
      return
    endif

    if (cutOn) then
      do b = 1, size(MOSE_domain%blk)
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          if (cutVol(b)%v(i,j,k) == 0._R8) cycle
          dt = MOSE_domain%blk(b)%dtlocal(i,j,k)
          mNoState = 0
          do c = 1, size(gen)
            call Gen_Packet( gen(c), IGLOO, b, i, j, k, sr, nostate )
            if (nostate .and. gen(c)%from /= mNoState) then
              nGenNoState = nGenNoState + 1
              mNoState    = gen(c)%from
            endif
            if (sr(1) == 0._R8) cycle
            gen(c)%blk(b)%a(:,i,j,k) = gen(c)%blk(b)%a(:,i,j,k) + sr*dt
          enddo
        enddo; enddo; enddo
      enddo
      return
    endif

    do b = 1, size(MOSE_domain%blk)
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        dt = MOSE_domain%blk(b)%dtlocal(i,j,k)
        mNoState = 0
        do c = 1, size(gen)
          call Gen_Packet( gen(c), IGLOO, b, i, j, k, sr, nostate )
          ! the channels of a material are consecutive
          if (nostate .and. gen(c)%from /= mNoState) then
            nGenNoState = nGenNoState + 1
            mNoState    = gen(c)%from
          endif
          if (sr(1) == 0._R8) cycle
          gen(c)%blk(b)%a(:,i,j,k) = gen(c)%blk(b)%a(:,i,j,k) + sr*dt
        enddo
      enddo; enddo; enddo
    enddo

  end subroutine IGLOO_Gen_Accumulate


  !> After a MOSE block: the generated mass its iterations made (IGLOO_Gen_Accumulate), which the gas did not get,
  !  handed to each ICE family a generation channel feeds. Amounts: born at once (add_birth, per volume). Rates: the
  !  rates of IGLOO's sources as they stand (srcOn; else 0), per volume, added to the family's imports
  !  (add_birth_rate; Law_Step_Start clears them at each coupling step's start). On a cut-overlap mesh the cells the
  !  coupler counts, per unit of the volume each stands for: a merged pair's at its holder, which ICE spreads over the
  !  pair per unit volume.
  !  sm: the totals, energies on the gas's formation scale; the stores emptied. Outside any parallel region.
  subroutine IGLOO_Gen_Deliver ( MOSE_domain, ICE_domain, IGLOO, srcOn, sm )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use ICE_Advanced_Types_m,  only: ICE_domain_type
    use IGLOO_module,          only: obj_IGLOO
    use ICE_Global_m,          only: ngroups
    use ICE_Mod_Exchange,      only: add_birth, add_birth_rate
    implicit none
    type(MOSE_domain_type), intent(in)    :: MOSE_domain
    type(ICE_domain_type),  intent(inout) :: ICE_domain
    type(obj_IGLOO),        intent(in)    :: IGLOO
    logical,                intent(in)    :: srcOn
    type(gen_t),            intent(out)   :: sm
    integer  :: b, g, i, j, k, c
    real(R8) :: vol, ac(6), sr(6), pk(6), dhg
    logical  :: asRate

    sm%nNoState = nGenNoState
    nGenNoState = 0
    asRate = gen(1)%asRate
    do g = 1, ngroups
      if (.not. any(gen(:)%to == g)) cycle
      ! the generated material's datum offset, whichever channel feeds it
      do c = 1, size(gen)
        if (gen(c)%to == g) dhg = gen(c)%dh
      enddo
      do b = 1, size(MOSE_domain%blk)
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          vol = MOSE_domain%blk(b)%vol(i,j,k)
          if (cutOn) then
            vol = cutVol(b)%v(i,j,k)
            if (vol == 0._R8) cycle
          endif
          ! rates: the births of family g from IGLOO's sources as they stand
          if (asRate .and. srcOn) then
            sr = 0._R8
            do c = 1, size(gen)
              if (gen(c)%to /= g) cycle
              call Gen_Packet( gen(c), IGLOO, b, i, j, k, pk )
              sr = sr + pk
            enddo
            if (sr(1) > 0._R8) call add_birth_rate( ICE_domain%blk(b), g, i, j, k, sr/vol )
            sm%rate(1:4) = sm%rate(1:4) + sr(1:4)
            sm%rate(5)   = sm%rate(5) + sr(5) + dhg*sr(1)
            sm%rate(6)   = sm%rate(6) + sr(6)
          endif
          ! the amounts of the block: out of the gas's books, and into ICE's state when they go as amounts
          ac = 0._R8
          do c = 1, size(gen)
            if (gen(c)%to == g) ac = ac + gen(c)%blk(b)%a(:,i,j,k)
          enddo
          if (all(ac == 0._R8)) cycle
          if (.not. asRate) call add_birth( ICE_domain%blk(b), g, i, j, k, ac/vol )
          sm%amount(1:4) = sm%amount(1:4) + ac(1:4)
          sm%amount(5)   = sm%amount(5) + ac(5) + dhg*ac(1)
          do c = 1, size(gen)
            if (gen(c)%to == g) gen(c)%blk(b)%a(:,i,j,k) = 0._R8
          enddo
        enddo; enddo; enddo
      enddo
    enddo

  end subroutine IGLOO_Gen_Deliver

  ! ---------------------------------------------------------------------------------------------
  ! MOSE's coarse levels (a start on its coarse grids): the finest grid filled from the level MOSE steps, and what the
  ! condensed solvers hand the gas restricted to that level. Outside any parallel region, unless said otherwise.
  ! ---------------------------------------------------------------------------------------------

  !> After MOSE stepped a coarser level: the finest grid, which IGLOO and ICE see, filled from it, its state
  !  prolongated level by level, then evaluated. Nothing when the finest grid does not lag.
  subroutine Fill_Finest_Grid ( MOSE_simulation )
    use MOSE_Advanced_Types_m, only: MOSE_simulation_type
    use MOSE_Config_Types_m,   only: MOSE_multigrid => obj_multigrid
    use MOSE_Mod_Multigrid,    only: Prolongation
    implicit none
    type(MOSE_simulation_type), intent(inout) :: MOSE_simulation
    integer :: m

    if ( .not. fineStale ) return
    do m = MOSE_multigrid%MG_level, 2, -1
      call Prolongation( Fine=MOSE_simulation%domain(m-1), Coarse=MOSE_simulation%domain(m) )
    enddo
    call Evaluate_Finest_Grid( MOSE_simulation%domain(1) )
    fineStale = .false.

  end subroutine Fill_Finest_Grid


  !> Before IGLOO's hand-off: the finest grid evaluated once when neither a MOSE iteration there nor a fill has done
  !  it in this run (IGLOO solves before MOSE's first iteration): its boundary records hold the inflow mass flow
  !  MOSExIGLOO hands IGLOO only from MOSE's evaluation of the gas.
  subroutine Evaluate_Gas_Once ( MOSE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    implicit none
    type(MOSE_domain_type), intent(inout) :: MOSE_domain

    if ( gasEvaluated ) return
    call Evaluate_Finest_Grid( MOSE_domain )

  end subroutine Evaluate_Gas_Once


  !> What a MOSE iteration computes on its finest grid, MOSE_domain, before its update (derived variables, dtlocal,
  !  ghosts, fluxes, boundary records: the inflow mass flow IGLOO takes), without the condensed sources: no update, no
  !  time step. Opens its own parallel regions.
  subroutine Evaluate_Finest_Grid ( MOSE_domain )
    use MOSE_Advanced_Types_m,    only: MOSE_domain_type
    use MOSE_Config_Types_m,      only: MOSE_time_scheme => obj_time_scheme
    use MOSE_Lib_Preconditioning, only: Update_Derived_Variables
    use MOSE_Mod_dt,              only: Compute_dt
    use MOSE_Mod_Explicit,        only: Assemble_Residual
    implicit none
    type(MOSE_domain_type), intent(inout) :: MOSE_domain

    !$omp parallel
    call Update_Derived_Variables( MOSE_domain )
    !$omp end parallel
    MOSE_domain%dtglobal = 1d5
    call Compute_dt( MOSE_domain, MOSE_time_scheme%cfl, MOSE_time_scheme%vnn, MOSE_time_scheme%rampa_cfl_iter )
    !$omp parallel
    call Assemble_Residual( MOSE_domain, No_Source )
    !$omp end parallel
    gasEvaluated = .true.

  end subroutine Evaluate_Finest_Grid


  !> The external routine of the finest grid's residual when the coupler evaluates it: no source.
  subroutine No_Source ( MOSE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    implicit none
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
  end subroutine No_Source


  !> Before a MOSE iteration: on a coarser level than the finest grid, what the condensed sources in force (IGLOO_src,
  !  ICE_src) hand the gas restricted to it, when that level or those sources changed since the last restriction
  !  (rebuilt); the finest grid then lags the level until Fill_Finest_Grid.
  subroutine Before_MOSE_Iteration ( MOSE_simulation, IGLOO, ICE_simulation, IGLOO_src, ICE_src, rebuilt )
    use MOSE_Advanced_Types_m, only: MOSE_simulation_type
    use MOSE_Config_Types_m,   only: MOSE_multigrid => obj_multigrid
    use ICE_Advanced_Types_m,  only: ICE_simulation_type
    use IGLOO_module,          only: obj_IGLOO
    implicit none
    type(MOSE_simulation_type), intent(in)  :: MOSE_simulation
    type(obj_IGLOO),            intent(in)  :: IGLOO
    type(ICE_simulation_type),  intent(in)  :: ICE_simulation
    type(source_state_t),       intent(in)  :: IGLOO_src, ICE_src
    logical,                    intent(out) :: rebuilt
    integer :: lev

    lev       = MOSE_multigrid%MG_level
    rebuilt   = .false.
    fineStale = lev > 1
    ! an iteration on the finest grid evaluates its gas
    if ( lev == 1 ) gasEvaluated = .true.
    if ( lev == 1 ) return
    if ( lev == coarse%held .and. Same_State(IGLOO_src, coarse%iglooAt) .and. Same_State(ICE_src, coarse%iceAt) ) return

    nTotals = 0
    call Coarse_Level_Setup( MOSE_simulation%domain(1), MOSE_simulation%domain(lev) )
    if ( IGLOO_src%ready ) call Restrict_IGLOO( MOSE_simulation%domain(1), MOSE_simulation%domain(lev), IGLOO, &
                                                IGLOO_src%eulerian )
    if ( ICE_src%ready ) call Restrict_ICE( MOSE_simulation%domain(1), MOSE_simulation%domain(lev), &
                                            ICE_simulation%domain(1) )
    coarse%held    = lev
    coarse%iglooAt = IGLOO_src
    coarse%iceAt   = ICE_src
    rebuilt        = .true.

  contains

    !> The same sources in force: produced by the same solve.
    logical function Same_State ( a, b )
      type(source_state_t), intent(in) :: a, b
      Same_State = (a%ready .eqv. b%ready) .and. (a%eulerian .eqv. b%eulerian) .and. a%cycle == b%cycle .and. &
                   a%step == b%step
    end function Same_State

  end subroutine Before_MOSE_Iteration


  !> The totals of the last restriction (Before_MOSE_Iteration), for the report.
  function Restricted_Totals () result( t )
    implicit none
    type(restricted_t), allocatable :: t(:)

    allocate(t(nTotals))
    if (nTotals > 0) t = totals(1:nTotals)

  end function Restricted_Totals


  !> One total of a restriction recorded: who, what, block b, the finest grid's f, the coarse level's c, magnitude a.
  subroutine Add_Total ( who, what, b, f, c, a )
    implicit none
    character(len=*), intent(in) :: who, what
    integer,          intent(in) :: b
    real(R8),         intent(in) :: f, c, a
    type(restricted_t), allocatable :: more(:)

    if (.not. allocated(totals)) allocate(totals(64))
    if (nTotals == size(totals)) then
      allocate(more(2*size(totals)))
      more(1:nTotals) = totals
      call move_alloc(more, totals)
    endif
    nTotals = nTotals + 1
    totals(nTotals) = restricted_t( who=who, what=what, b=b, onFine=f, onCoarse=c, magnitude=a )

  end subroutine Add_Total


  !> The coarse level crs set up: per block the sub-cells per coarse cell (finest-grid cells over coarse cells) and
  !  their volume. Stops on a level whose cells do not hold a whole number of the finest grid's.
  subroutine Coarse_Level_Setup ( fine, crs )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    implicit none
    type(MOSE_domain_type), intent(in) :: fine, crs
    integer :: b, n(3), r(3), lo(3), hi(3), ci, cj, ck

    if (coarse%level == crs%mg_level) return
    if (allocated(coarse%ratio)) deallocate(coarse%ratio)
    if (allocated(coarse%vol))   deallocate(coarse%vol)
    allocate(coarse%ratio(3, size(crs%blk)), coarse%vol(size(crs%blk)))
    do b = 1, size(crs%blk)
      n = crs%blk(b)%dim
      if (any(mod(fine%blk(b)%dim, n) /= 0)) then
        write(*,'(A,I0,A,I0,A,3(1X,I0),A,3(1X,I0),A)') E_//'block ', b, ' of MOSE''s grid level ', crs%mg_level, &
          ' has', n, ' cells against', fine%blk(b)%dim, ' on the finest grid: not a whole number of sub-cells per cell'
        error stop 1
      endif
      r = fine%blk(b)%dim / n
      coarse%ratio(:,b) = r
      allocate(coarse%vol(b)%v(n(1), n(2), n(3)))
      do ck = 1, n(3)
      do cj = 1, n(2)
      do ci = 1, n(1)
        lo = ([ci, cj, ck] - 1)*r + 1
        hi = [ci, cj, ck]*r
        coarse%vol(b)%v(ci,cj,ck) = sum(fine%blk(b)%vol(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)))
      enddo; enddo; enddo
    enddo
    coarse%level = crs%mg_level

  end subroutine Coarse_Level_Setup


  !> The coarse cell (block b) a cell (i, j, k) of the finest grid lies in.
  pure function Parent ( b, i, j, k ) result( c )
    implicit none
    integer, intent(in) :: b, i, j, k
    integer :: c(3)

    c = ([i, j, k] - 1)/coarse%ratio(:,b) + 1

  end function Parent


  !> What IGLOO hands the gas, restricted to the coarse level crs. Source mode: IGLOO_Cell's rates and each
  !  generation channel's (Gen_Packet) summed over the sub-cells, which are not linear in IGLOO's fields; the
  !  sub-cells whose generated mass took no parcel's state counted once per material. Eulerian mode: the fields,
  !  density and number by volume, velocity and temperature by mass. The totals of every row, for the report.
  subroutine Restrict_IGLOO ( fine, crs, IGLOO, eulerian )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: np, nprim
    use IGLOO_module,          only: obj_IGLOO
    use IGLOO_variables,       only: toll
    implicit none
    type(MOSE_domain_type), intent(in) :: fine, crs
    type(obj_IGLOO),        intent(in) :: IGLOO
    logical,                intent(in) :: eulerian
    character(len=6), parameter :: EUL_NAME(6) = [character(len=6) :: 'mass', 'number', 'rhou', 'rhov', 'rhow', 'rhoT']
    integer  :: b, m, c, q, n(3), i, j, k, p(3), mNoState
    real(R8) :: r(nprim), datum, sr(6), v, ft(6), at(6), ct(6), rt(nprim), ra(nprim)
    logical  :: nostate
    character(len=32) :: nm

    if (allocated(coarse%igloo)) deallocate(coarse%igloo)
    if (allocated(coarse%gen))   deallocate(coarse%gen)
    if (allocated(coarse%genNoState)) deallocate(coarse%genNoState)
    if (allocated(coarse%eul))   deallocate(coarse%eul)

    if (.not. eulerian) then
      allocate(coarse%igloo(size(crs%blk)), coarse%gen(size(crs%blk), size(gen)), coarse%genNoState(size(crs%blk)))
      do b = 1, size(crs%blk)
        n = crs%blk(b)%dim
        allocate(coarse%igloo(b)%w(nprim, n(1), n(2), n(3)), source=0._R8)
        allocate(coarse%genNoState(b)%v(n(1), n(2), n(3)), source=0._R8)
        do c = 1, size(gen)
          allocate(coarse%gen(b,c)%w(6, n(1), n(2), n(3)), source=0._R8)
        enddo
        rt = 0._R8; ra = 0._R8
        do k = 1, fine%blk(b)%dim(3)
        do j = 1, fine%blk(b)%dim(2)
        do i = 1, fine%blk(b)%dim(1)
          p = Parent( b, i, j, k )
          r = 0._R8
          call IGLOO_Cell ( IGLOO, b, i, j, k, r, datum )
          coarse%igloo(b)%w(:,p(1),p(2),p(3)) = coarse%igloo(b)%w(:,p(1),p(2),p(3)) + r
          rt = rt + r
          ra = ra + abs(r)
          mNoState = 0
          do c = 1, size(gen)
            call Gen_Packet( gen(c), IGLOO, b, i, j, k, sr, nostate )
            coarse%gen(b,c)%w(:,p(1),p(2),p(3)) = coarse%gen(b,c)%w(:,p(1),p(2),p(3)) + sr
            ! the channels of a material are consecutive
            if (nostate .and. gen(c)%from /= mNoState) then
              coarse%genNoState(b)%v(p(1),p(2),p(3)) = coarse%genNoState(b)%v(p(1),p(2),p(3)) + 1._R8
              mNoState = gen(c)%from
            endif
          enddo
        enddo; enddo; enddo
        call Add_Row_Totals( 'IGLOO', 'igloo-cell', b, rt, ra, coarse%igloo(b)%w, np )
      enddo
      return
    endif

    ! the Eulerian fields: density and number by volume, velocity and temperature by mass
    if (.not. allocated(IGLOO%euler)) return
    allocate(coarse%eul(size(crs%blk), size(IGLOO%euler, 2)))
    do b = 1, size(crs%blk)
      n = crs%blk(b)%dim
      do m = 1, size(coarse%eul, 2)
        if (.not. allocated(IGLOO%euler(b,m)%density)) cycle
        allocate(coarse%eul(b,m)%density(n(1), n(2), n(3)), coarse%eul(b,m)%np(n(1), n(2), n(3)), &
                 coarse%eul(b,m)%velocity(3, n(1), n(2), n(3)), coarse%eul(b,m)%temperature(n(1), n(2), n(3)))
        coarse%eul(b,m)%density = 0._R8; coarse%eul(b,m)%np = 0._R8
        coarse%eul(b,m)%velocity = 0._R8; coarse%eul(b,m)%temperature = 0._R8
        ft = 0._R8; at = 0._R8; ct = 0._R8
        ! the sub-cells' mass, number, momentum and mass times temperature, summed
        do k = 1, fine%blk(b)%dim(3)
        do j = 1, fine%blk(b)%dim(2)
        do i = 1, fine%blk(b)%dim(1)
          p = Parent( b, i, j, k )
          v = fine%blk(b)%vol(i,j,k)
          associate (fe => IGLOO%euler(b,m), ce => coarse%eul(b,m))
          ce%density(p(1),p(2),p(3))       = ce%density(p(1),p(2),p(3)) + fe%density(i,j,k)*v
          ce%np(p(1),p(2),p(3))            = ce%np(p(1),p(2),p(3)) + fe%np(i,j,k)*v
          ce%velocity(:,p(1),p(2),p(3))    = ce%velocity(:,p(1),p(2),p(3)) + fe%density(i,j,k)*fe%velocity(:,i,j,k)*v
          ce%temperature(p(1),p(2),p(3))   = ce%temperature(p(1),p(2),p(3)) + fe%density(i,j,k)*fe%temperature(i,j,k)*v
          ft = ft + [fe%density(i,j,k), fe%np(i,j,k), fe%density(i,j,k)*fe%velocity(:,i,j,k), &
                     fe%density(i,j,k)*fe%temperature(i,j,k)]*v
          at = at + abs([fe%density(i,j,k), fe%np(i,j,k), fe%density(i,j,k)*fe%velocity(:,i,j,k), &
                         fe%density(i,j,k)*fe%temperature(i,j,k)])*v
          end associate
        enddo; enddo; enddo
        ! per coarse cell: the sums over its volume, and over its mass
        associate (ce => coarse%eul(b,m))
        do k = 1, n(3)
        do j = 1, n(2)
        do i = 1, n(1)
          ct = ct + [ce%density(i,j,k), ce%np(i,j,k), ce%velocity(:,i,j,k), ce%temperature(i,j,k)]
          if (ce%density(i,j,k)/coarse%vol(b)%v(i,j,k) > toll) then
            ce%velocity(:,i,j,k) = ce%velocity(:,i,j,k)/ce%density(i,j,k)
            ce%temperature(i,j,k) = ce%temperature(i,j,k)/ce%density(i,j,k)
          else
            ce%velocity(:,i,j,k)  = 0._R8
            ce%temperature(i,j,k) = 0._R8
          endif
          ce%density(i,j,k) = ce%density(i,j,k)/coarse%vol(b)%v(i,j,k)
          ce%np(i,j,k)      = ce%np(i,j,k)/coarse%vol(b)%v(i,j,k)
        enddo; enddo; enddo
        end associate
        do q = 1, 6
          write(nm,'(A,I0,2A)') 'igloo-euler(', m, ')-', trim(EUL_NAME(q))
          call Add_Total( 'IGLOO', nm, b, ft(q), ct(q), at(q) )
        enddo
      enddo
    enddo

  end subroutine Restrict_IGLOO


  !> What ICE hands the gas, restricted to the coarse level crs: per family, ICE_Cell's rate with its removals' (the
  !  rates in force: a start on the coarse grids steps MOSE in pseudo-time, so they go as rates) times the sub-cells'
  !  volume, summed, over the coarse cell's own volume, which ICExMOSE multiplies back (on a curved mesh it is not the
  !  sub-cells' sum). The totals of every row, for the report.
  subroutine Restrict_ICE ( fine, crs, ICE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: np, nprim
    use ICE_Advanced_Types_m,  only: ICE_domain_type
    use ICE_Global_m,          only: ngroups, mat_of
    use ICE_Mod_Exchange,      only: exchange_t, exchange_rate
    implicit none
    type(MOSE_domain_type), intent(in) :: fine, crs
    type(ICE_domain_type),  intent(in) :: ICE_domain
    type(exchange_t) :: x
    integer  :: b, g, n(3), i, j, k, p(3), imat
    real(R8) :: r(nprim), datum, rt(nprim), ra(nprim)
    logical  :: mapped
    character(len=32) :: nm

    if (allocated(coarse%ice)) deallocate(coarse%ice)
    allocate(coarse%ice(size(crs%blk), ngroups))
    do b = 1, size(crs%blk)
      n = crs%blk(b)%dim
      do g = 1, ngroups
        imat   = mat_of(g)
        mapped = Converts(imat)
        allocate(coarse%ice(b,g)%w(nprim, n(1), n(2), n(3)), source=0._R8)
        rt = 0._R8; ra = 0._R8
        do k = 1, fine%blk(b)%dim(3)
        do j = 1, fine%blk(b)%dim(2)
        do i = 1, fine%blk(b)%dim(1)
          p = Parent( b, i, j, k )
          r = 0._R8
          x = exchange_rate( ICE_domain%blk(b), g, i, j, k )
          call ICE_Cell ( imat, mapped, x, r, datum )
          if (mapped) call Removal_Rate ( g, b, i, j, k, imat, 0._R8, r, datum )
          r = r*fine%blk(b)%vol(i,j,k)
          coarse%ice(b,g)%w(:,p(1),p(2),p(3)) = coarse%ice(b,g)%w(:,p(1),p(2),p(3)) + r
          rt = rt + r
          ra = ra + abs(r)
        enddo; enddo; enddo
        ! the totals as amounts per second (times the volumes), then per the coarse cell's volume
        write(nm,'(A,I0,A)') 'ice(', g, ')'
        call Add_Row_Totals( 'ICE', trim(nm), b, rt, ra, coarse%ice(b,g)%w, np )
        do k = 1, n(3)
        do j = 1, n(2)
        do i = 1, n(1)
          coarse%ice(b,g)%w(:,i,j,k) = coarse%ice(b,g)%w(:,i,j,k)/crs%blk(b)%vol(i,j,k)
        enddo; enddo; enddo
      enddo
    enddo

  end subroutine Restrict_ICE


  !> The totals of rows 1:nq of the coarse sums w of block b against the finest grid's, ft, and its magnitudes, at,
  !  each named by its row: <what>-rho(<species>), <what>-mom(<1..3>), <what>-energy.
  subroutine Add_Row_Totals ( who, what, b, ft, at, w, nq )
    use MOSE_Global_m, only: nsc, nu, np
    implicit none
    character(len=*), intent(in) :: who, what
    integer,          intent(in) :: b, nq
    real(R8),         intent(in) :: ft(:), at(:), w(:,:,:,:)
    integer :: q
    character(len=32) :: nm

    do q = 1, nq
      if (q <= nsc) then
        write(nm,'(2A,I0,A)') what, '-rho(', q, ')'
      elseif (q < np) then
        write(nm,'(2A,I0,A)') what, '-mom(', q - nu + 1, ')'
      else
        nm = what//'-energy'
      endif
      call Add_Total( who, nm, b, ft(q), sum(w(q,:,:,:)), at(q) )
    enddo

  end subroutine Add_Row_Totals

end module hydraMI2_Mod_Coupling
