!> What the coupling amounts to, for the log. Nothing here acts on the solution.
!    setup         : what got built, the overset-mesh warning, the gas inventory the books start from (Report_Start)
!    every block   : the frozen-source notices; the books of what the block handed the gas and, under [MI2-Coupling]
!                    report, its [MI2-report] lines (Report_Block_Start ... Report_Block_End); on a start on MOSE's
!                    coarse grids, the totals of each restriction of the condensed sources (Report_Coarse_Sources)
!    end of run    : the floor-guard count and the closed-domain mass and energy balances (Report_End)
!  What a solver hands the gas is summed by hydraMI2_Mod_Coupling (IGLOO_Handed, ICE_Handed, Removals_Handed),
!  from the same cell kernels the injection applies.
module hydraMI2_Report
  use hydraMI2_MPI, only: is_local_block, Global_Min, Global_Max, Global_Sum_I, Chain_Take, Chain_Pass, Chain_End
  use iso_fortran_env,       only: R8 => real64
  use hydraMI2_Mod_Coupling, only: handed_t

  implicit none
  private

  public :: Report_Start, Report_Grids, Report_Frozen_Sources, Report_Values, Report_Inlet
  public :: Report_Block_Start, Report_Block_End, Report_End, Report_Coarse_Sources, Report_Parcels

  !> The books: the mass of each gas species [kg] (allocated by the first block or delivery that carries a mass
  !  coupling), the energy [J] and its datum-offset part, handed to the gas over the run.
  real(R8), allocatable :: massInjected(:)
  real(R8) :: energyInjected = 0._R8, energyDatumPart = 0._R8
  logical  :: energyAudited  = .false.
  !> Blocks whose IGLOO sources were Eulerian (mass-inert), left out of the books.
  integer  :: nAuditSkipped = 0

  !> The gas inventory at the start of the run: mass per species [kg], total energy [J], mean T [K].
  real(R8), allocatable :: massGas0(:)
  real(R8) :: enGas0 = 0._R8, Tgas0 = 0._R8

  !> The current MOSE block: its domain clock at the start and, under report, the gas momentum and energy there.
  real(R8) :: tBlock0 = 0._R8, momBlock0(3) = 0._R8, enBlock0 = 0._R8
  !> A step IGLOO shares, under report: its parcels' mass [kg], momentum (3) [kg m/s] and energy [J] at the start.
  real(R8) :: parcels0(5) = 0._R8

  !> The cumulative MOSE iteration of the last frozen-source notice.
  integer :: frozenPrintIter = -1

contains

  ! ---------------------------------------------------------------------------------------------
  ! Setup
  ! ---------------------------------------------------------------------------------------------

  !> After every solver's setup: a warning on an overset mesh (gas faces of kind 102, whose overlap
  !  every sum over the domain counts once per block that covers it), and the gas inventory the balances start from.
  subroutine Report_Start ( MOSE_simulation, ICE_simulation, IGLOO )
    use MOSE_Advanced_Types_m,   only: MOSE_simulation_type
    use MOSE_Global_m,           only: nsc
    use ICE_Advanced_Types_m,    only: ICE_simulation_type
    use IGLOO_module,            only: obj_IGLOO
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    implicit none
    type(MOSE_simulation_type), intent(in) :: MOSE_simulation
    type(ICE_simulation_type),  intent(in) :: ICE_simulation
    type(obj_IGLOO),            intent(in) :: IGLOO
    real(R8) :: mgas, cvbar
    integer  :: i, n
    logical, allocatable :: has(:)

    associate ( gas => MOSE_simulation%domain(1) )

    allocate(massGas0(nsc))
    call Gas_Species_Mass    ( gas, massGas0 )
    call Gas_Total_Energy    ( gas, enGas0 )
    call Gas_Mean_Temperature( gas, Tgas0, mgas, cvbar )

    if ( .not. allocated(gas%bc) ) return
    allocate(has(gas%nb)); has = .false.
    n = 0
    do i = 1, size(gas%bc)
      if ( gas%bc(i)%type /= 102 ) cycle
      n = n + 1
      has(gas%bc(i)%b) = .true.
    enddo
    if ( n > 0 ) write(*,'(A,I0,A,I0,A)') ' [WARNING] MI2: an overset mesh: ', n, ' chimera (102) boundary cells on ', &
      count(has), ' block(s). The coupler''s sums over the domain (the report and the balances) count an overlap '// &
      'once per block that covers it, uncorrected'

    end associate

  end subroutine Report_Start


  !> The grids of the solvers that run (a group of the Coupling section, hydra_MI2).
  subroutine Report_Grids ( MOSE_simulation, ICE_simulation, IGLOO )
    use MOSE_Advanced_Types_m,   only: MOSE_simulation_type
    use ICE_Advanced_Types_m,    only: ICE_simulation_type
    use IGLOO_module,            only: obj_IGLOO
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use hydra_Mod_Print,         only: Print_Group, Print_Item
    implicit none
    type(MOSE_simulation_type), intent(in) :: MOSE_simulation
    type(ICE_simulation_type),  intent(in) :: ICE_simulation
    type(obj_IGLOO),            intent(in) :: IGLOO

    call Print_Group('Solvers')
    call Print_Item('MOSE', Blocks(MOSE_simulation%domain(1)%nb))
    if (hydra_MI2_obj%run_ICE) call Print_Item('ICE', Blocks(ICE_simulation%domain(1)%nb))
    if (hydra_MI2_obj%run_IGLOO) call Print_Item('IGLOO', Blocks(size(IGLOO%geoblock))//', '// &
                                                 Count_Of(size(IGLOO%material), 'material'))

  contains

    function Blocks ( n ) result( t )
      integer, intent(in) :: n
      character(len=:), allocatable :: t
      t = Count_Of(n, 'block')
    end function Blocks

    function Count_Of ( n, what ) result( t )
      integer,          intent(in) :: n
      character(len=*), intent(in) :: what
      character(len=:), allocatable :: t
      character(len=16) :: a
      write(a,'(I0)') n
      t = trim(a)//' '//what//merge('s', ' ', n /= 1)
      t = trim(t)
    end function Count_Of

  end subroutine Report_Grids


  ! ---------------------------------------------------------------------------------------------
  ! Every coupling step
  ! ---------------------------------------------------------------------------------------------

  !> Announce sources frozen this cycle (X-iter(n_cycle) = 0, sources already produced): at the first coupling step
  !  of the cycle, then at [MOSE-IO] shell-diter cadence.
  subroutine Report_Frozen_Sources ( IGLOO_src, ICE_src, n_cycle, n_couple )
    use MOSE_Config_Types_m,     only: MOSE_sim => obj_sim_param, MOSE_io => obj_io
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj, IGLOO_NONE
    use hydraMI2_Mod_Coupling,   only: source_state_t
    implicit none
    type(source_state_t), intent(in) :: IGLOO_src, ICE_src
    integer,              intent(in) :: n_cycle, n_couple
    character(len=*), parameter :: FMT = '(A,I0,A,I0,A,I0,A,I0,A,I0,A)'
    integer :: iterNow, cadence
    logical :: iglooFrozen, iceFrozen

    ! X_iter has size 1 when its solver is off, and its sources are then never ready
    iglooFrozen = .false.
    if ( IGLOO_src%ready ) iglooFrozen = hydra_MI2_obj%IGLOO_coupling(n_cycle) == IGLOO_NONE
    iceFrozen = .false.
    if ( ICE_src%ready )   iceFrozen   = hydra_MI2_obj%ICE_iter(n_cycle) == 0
    if ( .not. (iglooFrozen .or. iceFrozen) ) return

    iterNow = MOSE_sim%iter_general
    cadence = max(MOSE_io%shell_diter, 1)
    if ( n_couple /= 1 .and. frozenPrintIter >= 0 .and. iterNow/cadence <= frozenPrintIter/cadence ) return
    frozenPrintIter = iterNow

    if ( iglooFrozen ) write(*,FMT) &
      ' [MI2] IGLOO source FROZEN this cycle (IGLOO-coupling = none): the gas keeps the sources produced in cycle ', &
      IGLOO_src%cycle, ', coupling step ', IGLOO_src%step, '  [cycle ', n_cycle, ', step ', n_couple, &
      ', MOSE iter ', iterNow, ']'
    if ( iceFrozen .and. ICE_src%cycle > 0 ) write(*,FMT) &
      ' [MI2] ICE source FROZEN this cycle (ICE-iter = 0): the gas keeps the sources produced in cycle ', &
      ICE_src%cycle, ', coupling step ', ICE_src%step, '  [cycle ', n_cycle, ', step ', n_couple, &
      ', MOSE iter ', iterNow, ']'
    if ( iceFrozen .and. ICE_src%cycle == 0 ) write(*,'(A,I0,A,I0,A,I0,A)') &
      ' [MI2] ICE source FROZEN this cycle (ICE-iter = 0): the gas keeps the sources read at the restart  [cycle ', &
      n_cycle, ', step ', n_couple, ', MOSE iter ', iterNow, ']'

  end subroutine Report_Frozen_Sources


  !> A step IGLOO shares, under report: the totals of IGLOO's parcels in flight over its materials (parcel_totals) at
  !  the start of the step (start), and at its end the line igloo-parcels: mass, momentum (3), energy at both; then
  !  igloo-injected: per material, the mass its inlet faces released and the mass they hold (injected_totals).
  subroutine Report_Parcels ( IGLOO, start )
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use IGLOO_module,            only: obj_IGLOO
    use IGLOO_Mod_Step,          only: parcel_totals, injected_totals
    implicit none
    type(obj_IGLOO), intent(in) :: IGLOO
    logical,         intent(in) :: start
    real(R8) :: tot(5), mass, momentum(3), energy, pending
    real(R8), allocatable :: inj(:)
    integer  :: m

    if ( .not. hydra_MI2_obj%report ) return
    tot = 0._R8
    do m = 1, size(IGLOO%material)
      call parcel_totals( IGLOO, m, mass, momentum, energy )
      tot = tot + [mass, momentum, energy]
    enddo
    if ( start ) then
      parcels0 = tot
    else
      call Report_Values( 'igloo-parcels', [parcels0, tot] )
      allocate( inj(2*size(IGLOO%material)) )
      do m = 1, size(IGLOO%material)
        call injected_totals( IGLOO, m, mass, momentum, energy, pending )
        inj(2*m-1:2*m) = [mass, pending]
      enddo
      call Report_Values( 'igloo-injected', inj )
    endif

  end subroutine Report_Parcels


  !> One [MI2-report] line: the tag, then the values.
  subroutine Report_Values ( tag, v )
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    implicit none
    character(len=*), intent(in) :: tag
    real(R8),         intent(in) :: v(:)

    if ( .not. hydra_MI2_obj%report ) return
    write(*,'(A,*(ES24.16))') ' [MI2-report] '//tag, v

  end subroutine Report_Values


  !> The [MI2-report] line of what a solver handed the gas: the mass into the gas species, momentum, energy.
  subroutine Report_Handed ( tag, h )
    implicit none
    character(len=*), intent(in) :: tag
    type(handed_t),   intent(in) :: h

    call Report_Values( tag, [Mass_Of(h), h%mom, h%energy] )

  end subroutine Report_Handed


  !> The [MI2-report] line of the inflow mass flow MOSExIGLOO handed IGLOO, and the face records carrying it.
  subroutine Report_Inlet ( mdot, n )
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    implicit none
    real(R8), intent(in) :: mdot
    integer,  intent(in) :: n

    if ( .not. hydra_MI2_obj%report ) return
    write(*,'(A,ES24.16,I10)') ' [MI2-report] igloo-inlet-mdot', mdot, n

  end subroutine Report_Inlet


  !> Before a MOSE block: its domain clock, and under report the gas momentum and energy.
  subroutine Report_Block_Start ( MOSE_domain )
    use MOSE_Advanced_Types_m,   only: MOSE_domain_type
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain

    tBlock0 = MOSE_domain%time
    if ( .not. hydra_MI2_obj%report ) return
    call Gas_Momentum    ( MOSE_domain, momBlock0 )
    call Gas_Total_Energy( MOSE_domain, enBlock0 )

  end subroutine Report_Block_Start


  !> After a MOSE block: what it handed the gas, into the books and, under report, onto the log. ICE's stored
  !  removals (rm: the rates in force, or the amounts delivered) and IGLOO's generated mass given to ICE (sm); then the
  !  sources in force, before the solves of this coupling step replace them, over the block's clock; and what ICE's
  !  removals still hold. ICE_simulation is read only when ICE's sources are ready. iglooStep: a step IGLOO shared, what
  !  its stages handed the gas, weighed as the update weighs them (IGLOO's sources hold its last stage's rates).
  subroutine Report_Block_End ( MOSE_domain, ICE_simulation, IGLOO, IGLOO_src, ICE_src, n_cycle, n_couple, rm, sm, &
                                iglooStep )
    use MOSE_Advanced_Types_m,   only: MOSE_domain_type
    use ICE_Advanced_Types_m,    only: ICE_simulation_type
    use ICE_Global_m,            only: ngroups
    use IGLOO_module,            only: obj_IGLOO
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use hydraMI2_Chemistry,      only: chemICE
    use hydraMI2_Law_Channels,   only: lawsOn, Laws_Handed, Report_Channels
    use MOSE_Global_m,           only: nsc
    use hydraMI2_Mod_Coupling,   only: source_state_t, removals_t, gen_t, handRates, genIGOn, &
                                       IGLOO_Handed, ICE_Handed, Removals_Handed
    use IGLOO_Mod_Step,          only: relaxation_time
    implicit none
    type(MOSE_domain_type),    intent(in) :: MOSE_domain
    type(ICE_simulation_type), intent(in) :: ICE_simulation
    type(obj_IGLOO),           intent(in) :: IGLOO
    type(source_state_t),      intent(in) :: IGLOO_src, ICE_src
    integer,                   intent(in) :: n_cycle, n_couple
    type(removals_t),          intent(in) :: rm
    type(gen_t),               intent(in) :: sm
    type(handed_t), optional,  intent(in) :: iglooStep
    type(handed_t) :: hIGLOO, hICE, hLaw
    real(R8) :: dt, mom1(3), en1, tau(2)
    integer  :: b, g, n(3)
    logical  :: iglooSrc

    ! ICE's removals and IGLOO's generated mass, between the solvers' steps
    if ( rm%asRate .and. allocated(rm%h%mass) ) call Report_Handed( 'ice-removed-rate', rm%h )
    if ( rm%shared ) then
      ! the removals carry mass only when an ICE material converts (rm%h%mass then allocated)
      if ( allocated(rm%h%mass) ) call Book( rm%h, 1._R8 )
      call Report_Handed( 'ice-removed-delivered', rm%h )
    endif
    if ( genIGOn ) then
      if ( handRates ) then
        call Report_Values( 'igloo-gen-withheld', sm%amount )
        call Report_Values( 'igloo-gen-rate', sm%rate )
      else
        call Report_Values( 'igloo-gen-delivered', sm%amount )
      endif
      if ( sm%nNoState > 0 ) write(*,'(A,I0,A)') ' [WARNING] MI2: in ', sm%nNoState, ' cells of this block''s '// &
        'iterations a generated mass was born with no parcel''s state in IGLOO''s columns: at rest, at T_datum_ref'
    endif

    ! the sources in force over the block (IGLOO's Eulerian branch is mass-inert: left out of the books)
    dt       = MOSE_domain%time - tBlock0
    iglooSrc = IGLOO_src%ready .and. .not. IGLOO_src%eulerian
    if ( iglooSrc ) then
      if ( present(iglooStep) ) then
        hIGLOO = iglooStep
      else
        hIGLOO = IGLOO_Handed( MOSE_domain, IGLOO )
      endif
      call Book( hIGLOO, dt )
    elseif ( IGLOO_src%ready ) then
      nAuditSkipped = nAuditSkipped + 1
    endif
    if ( ICE_src%ready ) then
      hICE = ICE_Handed( MOSE_domain, ICE_simulation%domain(1) )
      if ( chemICE%active ) call Book( hICE, dt )
    endif
    ! the mass channels of [MI2-Channels]
    if ( lawsOn ) then
      allocate(hLaw%mass(nsc))
      call Laws_Handed( MOSE_domain, hLaw%mass, hLaw%mom, hLaw%energy, hLaw%datum )
      call Book( hLaw, dt )
    endif

    if ( .not. hydra_MI2_obj%report ) return
    call Gas_Momentum    ( MOSE_domain, mom1 )
    call Gas_Total_Energy( MOSE_domain, en1 )
    write(*,'(A,I0,A,I0,2(A,ES24.16))') ' [MI2-report] cycle ', n_cycle, ' step ', n_couple, &
                                         ' t0 ', tBlock0, ' t1 ', MOSE_domain%time
    call Report_Values( 'gas-momentum', [momBlock0, mom1] )
    call Report_Values( 'gas-energy',   [enBlock0, en1] )
    if ( ICE_src%ready ) then
      ! the range of ICE's relaxation time over the interior cells and the families
      tau = [huge(1._R8), -huge(1._R8)]
      do b = 1, size(MOSE_domain%blk)
        if (.not. is_local_block(b)) cycle
        n = MOSE_domain%blk(b)%dim(1:3)
        do g = 1, ngroups
          associate ( t => ICE_simulation%domain(1)%blk(b)%cond_phase(g)%tau(1:n(1),1:n(2),1:n(3)) )
          tau = [min(tau(1), minval(t)), max(tau(2), maxval(t))]
          end associate
        enddo
      enddo
      call Global_Min( tau(1) )
      call Global_Max( tau(2) )
      call Report_Values( 'ice-to-gas', [hICE%mom, hICE%energy, tau] )
      if ( chemICE%active ) then
        call Report_Values( 'ice-to-gas-mass', [Mass_Of(hICE)] )
        call Report_Handed( 'ice-removed-stored', Removals_Handed( MOSE_domain, 1._R8 ) )
      endif
    endif
    if ( iglooSrc ) then
      ! a step IGLOO shared: IGLOO's relaxation time last, as ice-to-gas carries ICE's
      if ( present(iglooStep) ) then
        call Report_Values( 'igloo-to-gas', [hIGLOO%mom, hIGLOO%energy, Mass_Of(hIGLOO), relaxation_time(IGLOO)] )
      else
        call Report_Values( 'igloo-to-gas', [hIGLOO%mom, hIGLOO%energy, Mass_Of(hIGLOO)] )
      endif
    endif
    if ( lawsOn ) then
      call Report_Values( 'channels-to-gas', [hLaw%mom, hLaw%energy, Mass_Of(hLaw)] )
      call Report_Channels( MOSE_domain )
    endif

  end subroutine Report_Block_End


  !> Under report, after the condensed sources were restricted to level, the one MOSE steps on a start on its coarse
  !  grids (Before_MOSE_Iteration): per block and quantity, the finest grid's total, the coarse level's, the sum of
  !  magnitudes on the finest grid; then, per row of the residual, what IGLOO's, ICE's and the law channels' per-stage
  !  routines subtract on copies of that level and of the finest grid (Residual_Probe; no relaxation, no floor guard).
  subroutine Report_Coarse_Sources ( MOSE_simulation, level, IGLOO, ICE_simulation, IGLOO_src, ICE_src )
    use MOSE_Advanced_Types_m,   only: MOSE_simulation_type, MOSE_domain_type
    use ICE_Advanced_Types_m,    only: ICE_simulation_type
    use IGLOO_module,            only: obj_IGLOO
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    use hydraMI2_Mod_Coupling,   only: source_state_t, restricted_t, Restricted_Totals, IGLOOxMOSE, ICExMOSE
    use hydraMI2_Law_Channels,   only: lawsOn, LawxMOSE
    implicit none
    type(MOSE_simulation_type), intent(in) :: MOSE_simulation
    integer,                    intent(in) :: level
    type(obj_IGLOO),            intent(in) :: IGLOO
    type(ICE_simulation_type),  intent(in) :: ICE_simulation
    type(source_state_t),       intent(in) :: IGLOO_src, ICE_src
    type(restricted_t), allocatable :: t(:)
    type(MOSE_domain_type) :: crs, fine

    if ( .not. hydra_MI2_obj%report ) return
    ! nothing to probe without a source or a channel
    if ( .not. (IGLOO_src%ready .or. ICE_src%ready .or. lawsOn) ) return
    t = Restricted_Totals()
    if ( IGLOO_src%ready ) call Lines( 'IGLOO' )
    if ( ICE_src%ready )   call Lines( 'ICE' )

    call Residual_Probe( MOSE_simulation%domain(level), crs )
    call Residual_Probe( MOSE_simulation%domain(1), fine )
    if ( IGLOO_src%ready ) then
      !$omp parallel
      call IGLOOxMOSE( fine, IGLOO, IGLOO_src%eulerian, 1, 1, 1._R8 )
      call IGLOOxMOSE( crs, IGLOO, IGLOO_src%eulerian, 1, 1, 1._R8 )
      !$omp end parallel
      call Report_Probe( trim(merge('igloo-euler ', 'igloo-source', IGLOO_src%eulerian)), fine, crs )
    endif
    if ( ICE_src%ready ) then
      !$omp parallel
      call ICExMOSE( fine, ICE_simulation%domain(1) )
      call ICExMOSE( crs, ICE_simulation%domain(1) )
      !$omp end parallel
      call Report_Probe( 'ice', fine, crs )
    endif
    if ( lawsOn ) then
      !$omp parallel
      call LawxMOSE( fine, asked=.true. )
      call LawxMOSE( crs, asked=.true. )
      !$omp end parallel
      call Report_Probe( 'channels', fine, crs )
    endif

  contains

    subroutine Lines ( who )
      character(len=*), intent(in) :: who
      integer :: n
      write(*,'(A,I0)') ' [MI2-report] restricted '//who//' to level ', level
      do n = 1, size(t)
        if ( trim(t(n)%who) /= who ) cycle
        write(*,'(A,I0,1X,A,3ES24.16)') ' [MI2-report] restricted block ', t(n)%b, trim(t(n)%what), t(n)%onFine, &
          t(n)%onCoarse, t(n)%magnitude
      enddo
    end subroutine Lines

  end subroutine Report_Coarse_Sources


  !> probe, a copy of MOSE_domain's cells for the per-stage routines (level, cells, volumes, state) with a zero residual
  !  and a zero dtlocal (no floor guard), so that its residual is what they subtract. The blocks of this rank only.
  subroutine Residual_Probe ( MOSE_domain, probe )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    implicit none
    type(MOSE_domain_type), intent(in)  :: MOSE_domain
    type(MOSE_domain_type), intent(out) :: probe
    integer :: b

    probe%mg_level = MOSE_domain%mg_level
    allocate(probe%blk(size(MOSE_domain%blk)))
    do b = 1, size(MOSE_domain%blk)
      probe%blk(b)%dim = MOSE_domain%blk(b)%dim
      ! another rank's block: MOSE holds no gas of it here
      if (.not. is_local_block(b)) cycle
      allocate(probe%blk(b)%vol, source=MOSE_domain%blk(b)%vol)
      allocate(probe%blk(b)%P, source=MOSE_domain%blk(b)%P)
      allocate(probe%blk(b)%R, mold=MOSE_domain%blk(b)%R)
      allocate(probe%blk(b)%dtlocal, mold=MOSE_domain%blk(b)%dtlocal)
      probe%blk(b)%R       = 0._R8
      probe%blk(b)%dtlocal = 0._R8
    enddo

  end subroutine Residual_Probe


  !> The [MI2-report] lines 'residual level <m> <what> row <q>': per row of the residual, what a per-stage routine
  !  subtracted on the probes fine and crs (and the sum of its magnitudes on fine), summed cell by cell in block order
  !  over the ranks (Chain_Take, Chain_Pass, Chain_End: one rank's sums); the probes' residuals zeroed after.
  subroutine Report_Probe ( what, fine, crs )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: np
    implicit none
    character(len=*),       intent(in)    :: what
    type(MOSE_domain_type), intent(inout) :: fine, crs
    real(R8) :: ft(np), ct(np), at(np), c(2*np)
    integer  :: b, i, j, k, q

    ft = 0._R8; ct = 0._R8; at = 0._R8
    do b = 1, size(fine%blk)
      if (.not. is_local_block(b)) cycle
      c = [ft, at]
      call Chain_Take( b, c )
      ft = c(1:np); at = c(np+1:2*np)
      do k = 1, fine%blk(b)%dim(3)
      do j = 1, fine%blk(b)%dim(2)
      do i = 1, fine%blk(b)%dim(1)
        ft = ft - fine%blk(b)%R(1:np,i,j,k)
        at = at + abs(fine%blk(b)%R(1:np,i,j,k))
      enddo; enddo; enddo
      fine%blk(b)%R = 0._R8
      call Chain_Pass( b, [ft, at] )
    enddo
    c = [ft, at]
    call Chain_End( c )
    ft = c(1:np); at = c(np+1:2*np)
    do b = 1, size(crs%blk)
      if (.not. is_local_block(b)) cycle
      call Chain_Take( b, ct )
      do k = 1, crs%blk(b)%dim(3)
      do j = 1, crs%blk(b)%dim(2)
      do i = 1, crs%blk(b)%dim(1)
        ct = ct - crs%blk(b)%R(1:np,i,j,k)
      enddo; enddo; enddo
      crs%blk(b)%R = 0._R8
      call Chain_Pass( b, ct )
    enddo
    call Chain_End( ct )
    do q = 1, np
      write(*,'(A,I0,1X,A,A,I0,3ES24.16)') ' [MI2-report] residual level ', crs%mg_level, what, ' row ', q, &
        ft(q), ct(q), at(q)
    enddo

  end subroutine Report_Probe


  !> Add what h hands the gas, over dt (1 for an amount), to the books. A mass coupling opens the mass books.
  subroutine Book ( h, dt )
    implicit none
    type(handed_t), intent(in) :: h
    real(R8),       intent(in) :: dt

    if ( allocated(h%mass) .and. .not. allocated(massInjected) ) allocate(massInjected(size(h%mass)), source=0._R8)
    if ( .not. dt > 0._R8 ) return
    if ( allocated(h%mass) ) massInjected = massInjected + h%mass*dt
    energyInjected  = energyInjected  + h%energy*dt
    energyDatumPart = energyDatumPart + h%datum*dt
    energyAudited   = .true.

  end subroutine Book


  !> The mass h hands the gas species, all of them.
  pure real(R8) function Mass_Of ( h )
    implicit none
    type(handed_t), intent(in) :: h

    Mass_Of = 0._R8
    if ( allocated(h%mass) ) Mass_Of = sum(h%mass)

  end function Mass_Of


  ! ---------------------------------------------------------------------------------------------
  ! End of the run: the channels' limits, the floor-guard count and the books closed against the gas inventory. The
  ! balances are meaningful for a time-accurate run on a domain without boundary flux.
  ! ---------------------------------------------------------------------------------------------

  subroutine Report_End ( MOSE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use hydra_Config_Types_m,  only: hydra_obj_sim_param
    use hydraMI2_Mod_Coupling, only: nMassLimited, worstShortage
    use hydraMI2_Law_Channels, only: nLawLimited, nKeptShort, nKeptShortServed
    use hydra_Mod_Print,       only: Print_Section, Print_Close
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    ! the counters summed over the ranks, the shortage the largest (each rank counts its own blocks)
    integer  :: nLaw, nKept, nServed, nMass
    real(R8) :: worst

    nLaw = nLawLimited; nKept = nKeptShort; nServed = nKeptShortServed; nMass = nMassLimited; worst = worstShortage
    call Global_Sum_I( nLaw ); call Global_Sum_I( nKept ); call Global_Sum_I( nServed ); call Global_Sum_I( nMass )
    call Global_Max( worst )
    if ( nLaw > 0 ) write(*,'(A,I0,A)') ' [WARNING] MI2: [MI2-Channels]: ', nLaw, &
      ' (species, cell, iteration) limits: the gas could not give all that the laws asked for, and the channels '// &
      'moved less'
    if ( nKept > 0 ) write(*,'(A,I0,A,I0,A)') ' [MI2] [MI2-Channels]: the channels whose mass IGLOO already holds '// &
      'were short in ', nKept, ' (species, cell, iteration) in which other channels asked too; those took mass in ', &
      nServed, ' of them'
    if ( nMass > 0 ) write(*,'(A,I0,A,ES10.3,A)') ' [WARNING] MI2: the reaction guard scaled ', nMass, &
      ' (cell, stage) reactions down: a gas species a reaction consumes ran short, by at most ', worst, &
      ' of what it needed. The gas received no product of what it did not hold, and the condensed solver '// &
      'lost that mass all the same'

    if ( .not. (allocated(massInjected) .or. energyAudited) ) return
    call Print_Section( 'Balances of the run' )
    write(*,'(A)') '   What the coupler handed the gas against what the gas gained. They close on a domain without'
    write(*,'(A)') '   flow through its boundaries.'
    if ( .not. hydra_obj_sim_param%time_accurate ) &
      write(*,'(A)') '   [HYDRA-Parameters] time-accurate = false: pseudo-time integrals, not physical amounts.'
    if ( nAuditSkipped > 0 ) write(*,'(A,I0,A)') '   [WARNING] ', nAuditSkipped, ' coupling step(s) in IGLOO''s '// &
      'Eulerian mode are not in these totals.'
    if ( allocated(massInjected) ) call Report_Mass_Balance  ( MOSE_domain )
    if ( energyAudited )           call Report_Energy_Balance( MOSE_domain )
    call Print_Close()

  end subroutine Report_End


  !> The mass handed to the gas over the run, species by species, against the change of the gas's mass.
  subroutine Report_Mass_Balance ( MOSE_domain )
    use MOSE_Advanced_Types_m,   only: MOSE_domain_type
    use FLINT_Lib_Thermodynamic, only: species_names
    use hydra_Mod_Print,         only: Print_Group
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    real(R8) :: massGas1(size(massGas0)), dgas, den, floor_
    character(len=20) :: who
    integer  :: is

    ! handed vs gas gained, both measured at the same instant
    call Gas_Species_Mass( MOSE_domain, massGas1 )
    call Print_Group( 'Mass [kg]' )
    write(*,'(A)') '   species              handed           gained           rel. error'
    ! a species whose change is round-off on the total inventory is untouched
    floor_ = 1.e-12_R8 * max(sum(abs(massGas0)), tiny(1._R8))
    do is = 1, size(massGas1)
      write(who,'(I0,1X,A)') is, trim(adjustl(species_names(is)))
      dgas = massGas1(is) - massGas0(is)
      den  = max(abs(massInjected(is)), abs(dgas))
      if ( den <= floor_ ) then
        write(*,'(3X,A,T24,A)') who, 'untouched'
      else
        write(*,'(3X,A,T22,ES16.8,1X,ES16.8,3X,ES11.3)') who, massInjected(is), dgas, abs(dgas-massInjected(is))/den
      endif
    enddo
    write(*,'(3X,A,T22,ES16.8)') 'total', sum(massInjected)

  end subroutine Report_Mass_Balance


  !> The energy handed to the gas against its gain (datum-blind), and the gas's mass-weighted temperature with what the
  !  enthalpy-datum correction accounts for.
  subroutine Report_Energy_Balance ( MOSE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use hydra_Mod_Print,       only: Print_Group, Print_Item, Print_More
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    real(R8) :: enGas1, Tgas1, mGas1, cvGas1, den

    call Gas_Total_Energy    ( MOSE_domain, enGas1 )
    call Gas_Mean_Temperature( MOSE_domain, Tgas1, mGas1, cvGas1 )
    call Print_Group( 'Energy [J]' )
    call Print_Item( 'Handed', Num(energyInjected) )
    call Print_Item( 'of which the datum correction', Num(energyDatumPart) )
    call Print_Item( 'Gas gained', Num(enGas1 - enGas0) )
    den = max(abs(energyInjected), abs(enGas1-enGas0))
    if (den > 0._R8) call Print_Item( 'Rel. error', Num(abs((enGas1-enGas0) - energyInjected)/den, '(ES11.3)') )

    call Print_Group( 'Gas temperature, mass-weighted [K]' )
    call Print_Item( 'Start, end', Num(Tgas0, '(F14.6)')//' -> '//Num(Tgas1, '(F14.6)') )
    call Print_Item( 'Change', Num(Tgas1 - Tgas0, '(ES11.3)') )
    if ( abs(energyDatumPart) > 0._R8 .and. mGas1*cvGas1 > 0._R8 ) then
      call Print_Item( 'Frozen cv [J/(kg K)]', Num(cvGas1, '(F14.4)') )
      call Print_Item( 'Gas mass [kg]', Num(mGas1, '(ES12.4)') )
      call Print_Item( 'Energy without the datum [J]', Num(energyInjected - energyDatumPart) )
      call Print_Item( 'Change without the datum', Num((Tgas1-Tgas0) - energyDatumPart/(mGas1*cvGas1), '(F14.6)') )
      call Print_More( '(at the same evaporated mass: the invariant is the offset per kg printed at set-up)' )
    endif

  contains

    function Num ( x, fmt ) result( t )
      real(R8),                   intent(in) :: x
      character(len=*), optional, intent(in) :: fmt
      character(len=:), allocatable :: t
      character(len=32) :: a
      if (present(fmt)) then
        write(a, fmt) x
      else
        write(a,'(ES16.8)') x
      endif
      t = trim(adjustl(a))
    end function Num

  end subroutine Report_Energy_Balance


  ! ---------------------------------------------------------------------------------------------
  ! Gas inventories, over the interior cells
  ! ---------------------------------------------------------------------------------------------

  !> Mass of each gas species in the domain [kg] = SUM_cells rho_s*vol.
  subroutine Gas_Species_Mass ( MOSE_domain, mass )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: nsc
    implicit none
    type(MOSE_domain_type), intent(in)  :: MOSE_domain
    real(R8),               intent(out) :: mass(nsc)
    integer :: b, i, j, k, s

    mass = 0._R8
    do b = 1, size(MOSE_domain%blk)
      if (.not. is_local_block(b)) cycle
      call Chain_Take( b, mass )
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        do s = 1, nsc
          mass(s) = mass(s) + MOSE_domain%blk(b)%P(s,i,j,k) * MOSE_domain%blk(b)%vol(i,j,k)
        enddo
      enddo; enddo; enddo
      call Chain_Pass( b, mass )
    enddo
    call Chain_End( mass )

  end subroutine Gas_Species_Mass


  !> Gas momentum [kg m/s] = SUM_cells rho*u*vol.
  subroutine Gas_Momentum ( MOSE_domain, mom )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: nsc, nu, nw
    implicit none
    type(MOSE_domain_type), intent(in)  :: MOSE_domain
    real(R8),               intent(out) :: mom(3)
    integer :: b, i, j, k

    mom = 0._R8
    do b = 1, size(MOSE_domain%blk)
      if (.not. is_local_block(b)) cycle
      call Chain_Take( b, mom )
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        mom = mom + sum(MOSE_domain%blk(b)%P(1:nsc,i,j,k)) * MOSE_domain%blk(b)%P(nu:nw,i,j,k) &
                  * MOSE_domain%blk(b)%vol(i,j,k)
      enddo; enddo; enddo
      call Chain_Pass( b, mom )
    enddo
    call Chain_End( mom )

  end subroutine Gas_Momentum


  !> Total gas energy [J] = SUM_cells cons(np)*vol (kinetic energy included).
  subroutine Gas_Total_Energy ( MOSE_domain, energy )
    use MOSE_Advanced_Types_m,   only: MOSE_domain_type
    use MOSE_Global_m,           only: np
    use FLINT_Lib_Thermodynamic, only: prim2cons
    implicit none
    type(MOSE_domain_type), intent(in)  :: MOSE_domain
    real(R8),               intent(out) :: energy
    integer  :: b, i, j, k
    real(R8) :: cons(np)

    energy = 0._R8
    do b = 1, size(MOSE_domain%blk)
      if (.not. is_local_block(b)) cycle
      call Chain_Take( b, energy )
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        cons   = prim2cons( MOSE_domain%blk(b)%P(1:np,i,j,k) )
        energy = energy + cons(np) * MOSE_domain%blk(b)%vol(i,j,k)
      enddo; enddo; enddo
      call Chain_Pass( b, energy )
    enddo
    call Chain_End( energy )

  end subroutine Gas_Total_Energy


  !> Mass-weighted mean gas temperature [K], gas mass [kg] and mass-weighted frozen cv [J/kg/K].
  subroutine Gas_Mean_Temperature ( MOSE_domain, Tbar, mgas, cvbar )
    use MOSE_Advanced_Types_m,   only: MOSE_domain_type
    use MOSE_Global_m,           only: nsc, np
    use FLINT_Lib_Thermodynamic, only: EOS, co_rotot_Rtot, f_tabT, cp_tab, Ri_tab
    implicit none
    type(MOSE_domain_type), intent(in)  :: MOSE_domain
    real(R8),               intent(out) :: Tbar, mgas, cvbar
    integer  :: b, i, j, k, s
    real(R8) :: rho, R, T, dm, cvcell, c3(3)

    Tbar = 0._R8; mgas = 0._R8; cvbar = 0._R8
    do b = 1, size(MOSE_domain%blk)
      if (.not. is_local_block(b)) cycle
      c3 = [mgas, Tbar, cvbar]
      call Chain_Take( b, c3 )
      mgas = c3(1); Tbar = c3(2); cvbar = c3(3)
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        call co_rotot_Rtot ( MOSE_domain%blk(b)%P(1:nsc,i,j,k), rho, R )
        T    = EOS ( MOSE_domain%blk(b)%P(np,i,j,k), rho, R )
        dm   = rho * MOSE_domain%blk(b)%vol(i,j,k)
        cvcell = 0._R8
        do s = 1, nsc
          cvcell = cvcell + MOSE_domain%blk(b)%P(s,i,j,k) * ( f_tabT(T,s,cp_tab) - Ri_tab(s) )
        enddo
        mgas  = mgas  + dm
        Tbar  = Tbar  + dm*T
        cvbar = cvbar + cvcell * MOSE_domain%blk(b)%vol(i,j,k)
      enddo; enddo; enddo
      call Chain_Pass( b, [mgas, Tbar, cvbar] )
    enddo
    c3 = [mgas, Tbar, cvbar]
    call Chain_End( c3 )
    mgas = c3(1); Tbar = c3(2); cvbar = c3(3)
    if (mgas > 0._R8) then
      Tbar  = Tbar  / mgas
      cvbar = cvbar / mgas
    endif

  end subroutine Gas_Mean_Temperature

end module hydraMI2_Report
