!> hydra-MI2's mass channels: the mass a law moves between two solvers' entities, read from [MI2-Channels].
!
!  One line per channel:
!      <name> = <from> <to> <law> [key=value ...] [birth-d=<m>]
!  with <from> and <to> each gas:<species>, ICE:<material> or IGLOO:<material>, and <law> a law of hydraMI2_Laws with
!  its constants. The receiver takes the mass into the drops already in a cell (absorption), or, with birth-d, as new
!  drops of that diameter. Routes: gas -> ICE, gas -> IGLOO (condensation, collection of a species), ICE -> IGLOO and
!  IGLOO -> ICE (a transfer between the two condensed solvers).
!
!  The gas keeps the books, as for every route of the coupler (hydraMI2_Mod_Coupling): the mass leaves the donor at
!  its state and enters the gas's ledger at the donor's energy plus its datum offset; it leaves the ledger into the
!  receiver at the receiver's energy plus its own offset. The ledger's difference (the latent heat of a condensation,
!  the datum of a transfer) goes into the gas. A gas donor loses the species itself.
!
!  IGLOO takes in, and gives up, its share one sweep after it is asked (it splits a cell's mass among the parcels it
!  held there). So where IGLOO is one end, the other end follows what IGLOO reports it took or gave. IGLOO reports one
!  total per material and cell: the channels that asked for it share it as they asked (Share_Of).
!
!  A gas donor gives in one MOSE iteration at most the part GIVE of what a cell holds of its species (Limit_Donors),
!  first to the channels whose mass IGLOO already holds (kept), then to the others. The channels of each kind are cut
!  alike, with their momentum and energy, and a receiver that has not taken the mass in yet (ICE; IGLOO's births) gets
!  the mean of what the gas gave over the block. IGLOO absorbs before the gas gives: it is offered no more than one
!  iteration can give, and what the gas then cannot give is warned about.
!
!  Per coupling step:
!    Law_Step_Start       before MOSE's block: the laws' rates on the state the step starts from, booked; what ICE gives
!                         up to IGLOO's births, what IGLOO is offered and asked for. When IGLOO makes no sweep in the
!                         step, every channel with an IGLOO end keeps what its last sweep moved (Hold), as IGLOO's
!                         sources stay in force
!    LawxMOSE             MOSE's callback: the books, cut to what the gas can give, into MOSE's residual
!    Law_After_Iteration  after a MOSE iteration: the cut added to the block's mean
!    Law_After_MOSE       after MOSE's block: what the gas gave goes to ICE and to IGLOO's births
!    Law_After_IGLOO      after an IGLOO sweep: what IGLOO took or gave, handed to the other end and booked (these
!                         books stay in force, as IGLOO's sources do, until its next sweep)
!  Rates are per second. A channel with an ICE end needs a steady MOSE or ICE (the coupler's rates: a converged field
!  holds per unit time); gas -> IGLOO runs time-accurate too, as IGLOO's own sources do.
module hydraMI2_Law_Channels
  use iso_fortran_env, only: R8 => real64
  use hydraMI2_Laws,   only: law_t, law_cell_t

  implicit none
  private

  public :: Read_Law_Channels, Law_Step_Start, Law_After_Iteration, Law_After_MOSE, Law_After_IGLOO, LawxMOSE
  public :: Laws_Handed, Report_Channels, lawsOn, nLawLimited, nKeptShort, nKeptShortServed

  integer, parameter :: AT_GAS = 0, AT_ICE = 1, AT_IGLOO = 2
  character(len=5), parameter :: SOLVER(0:2) = ['gas  ', 'ICE  ', 'IGLOO']

  !> One end of a channel: where (AT_*), which entity (gas: species; ICE: family; IGLOO: material), the ICE family's
  !  material, its datum offset there.
  type :: end_t
    integer  :: at = AT_GAS, id = 0, mat = 0
    real(R8) :: dh = 0._R8
    character(len=64) :: name = ''
  end type end_t

  !> Values g(q, i, j, k) per cell of a block of MOSE's finest grid.
  type :: book_t
    real(R8), allocatable :: g(:,:,:,:)
  end type book_t

  !> A channel: its name, ends, law, birth diameter (0: absorption), the index of its gas donor in donor (0: the donor
  !  is not the gas). Per block, cell by cell:
  !    blk  its books, per unit volume and time: g(0) the datum part, g(1:np) what the gas gains in the residual's
  !         layout (a gas donor's species, momentum, energy), g(np+1) the mass the channel moves
  !    ask  what it asked for in this step: a mass to take in or to be born, per unit volume and time, with its velocity
  !         and temperature; of IGLOO, the packet offered to its parcels, or the mass asked of them (the cell's)
  !    got  with an IGLOO end: what IGLOO took or gave, [mass, momentum (3), energy] per unit volume and time
  !  kept: in this step, IGLOO already holds what the channel moves (it absorbs, or makes no sweep).
  !  short: the mass [kg/s] one end could not move with the other, this step; warned: said once.
  !  igloo: where IGLOO reports what it took or gave (Lagged), the mass [kg/s] its last sweep moved through the channel:
  !  the channel's share of exchange_rate's amounts summed over every cell, no volume taken (the report's count, beside
  !  the books').
  type :: law_channel_t
    character(len=64) :: name = ''
    type(end_t)  :: from, to
    type(law_t)  :: law
    real(R8)     :: d = 0._R8
    integer      :: gas = 0
    real(R8)     :: short = 0._R8, igloo = 0._R8
    logical      :: kept = .false., warned = .false.
    type(book_t), allocatable :: blk(:), ask(:), got(:)
  end type law_channel_t

  type(law_channel_t), allocatable :: ch(:)
  logical, protected :: lawsOn = .false.

  !> A gas species that channels take (id; n of them), and per cell the part of what they ask that the gas gives:
  !  NOW in the current MOSE iteration, MEAN over the block; LOST sums (1 - NOW) times the iterations' step over the
  !  block, TIME their step. NOW, MEAN and LOST are those of the kept channels, and KINDS further on of the others.
  integer, parameter :: NOW = 1, MEAN = 2, LOST = 3, KINDS = 3, TIME = 7
  type :: donor_t
    integer :: id = 0, n = 0
    type(book_t), allocatable :: blk(:)
  end type donor_t
  type(donor_t), allocatable :: donor(:)

  !> The part of what a cell holds of a species that the channels can take in one MOSE iteration: the rest is left to
  !  what else takes the species in it (the flow, the chemistry, the condensed solvers).
  real(R8), parameter :: GIVE = 0.5_R8
  !> NOW holds the current MOSE iteration's parts. nIter: the iterations of the current block.
  logical :: limited = .false.
  integer :: nIter = 0
  !> Number of (species, cell, iteration) limits on what the channels take from the gas.
  integer, protected :: nLawLimited = 0
  !> Number of (species, cell, iteration) in which the kept channels got less than they asked while channels of the
  !  other kind asked too, and of those in which the others took mass: none, as the kept are served first.
  integer, protected :: nKeptShort = 0, nKeptShortServed = 0

  !> The volume of every cell of MOSE's finest grid, per block (the books' cells), for a coarse level's sums.
  type(book_t), allocatable :: volFine(:)

  character(len=*), parameter :: E_ = ' [ERROR] MI2: [MI2-Channels] '
  character(len=*), parameter :: NEEDS_SOURCES = 'IGLOO absorbs and gives up mass with IGLOO-coupling = sources only, '// &
    'and a cycle has euler. Use sources in every cycle that runs IGLOO (a channel with birth-d into IGLOO runs with both)'

contains

  ! ---------------------------------------------------------------------------------------------
  ! Setup
  ! ---------------------------------------------------------------------------------------------

  !> Read [MI2-Channels] after every solver's setup: each line's ends, law and birth diameter; refuse what the coupler
  !  cannot move; the books opened over MOSE's blocks.
  subroutine Read_Law_Channels ( MOSE_domain, IGLOO )
    use Finer,                   only: file_ini
    use MOSE_Advanced_Types_m,   only: MOSE_domain_type
    use MOSE_Global_m,           only: np
    use IGLOO_module,            only: obj_IGLOO
    use hydraMI2_Laws,           only: Law_Setup
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(obj_IGLOO),        intent(in) :: IGLOO
    type(file_ini) :: fini
    character(len=:), allocatable :: pair(:), why
    character(len=256) :: tok(32)
    character(len=64)  :: keys(32), values(32)
    type(law_channel_t) :: c
    integer :: n, k, nk, e, b

    allocate(ch(0), donor(0))
    ! the books' cells, the finest grid's, and their volume
    allocate(volFine(size(MOSE_domain%blk)))
    do b = 1, size(MOSE_domain%blk)
      associate (d => MOSE_domain%blk(b)%dim)
      allocate(volFine(b)%g(1, d(1), d(2), d(3)))
      volFine(b)%g(1,:,:,:) = MOSE_domain%blk(b)%vol(1:d(1), 1:d(2), 1:d(3))
      end associate
    enddo
    call fini%load(filename='input.ini')
    if (.not. fini%has_section(section_name='MI2-Channels')) return
    do while (fini%loop(section_name='MI2-Channels', option_pairs=pair))
      c = law_channel_t()
      c%name = trim(pair(1))
      tok = ''
      read(pair(2),*,iostat=k) tok
      n = count(len_trim(tok) > 0)
      if (n < 3) call Refuse('"'//trim(pair(2))//'" does not read "<from> <to> <law> [key=value ...]"')
      c%from = End_Of(tok(1), IGLOO)
      c%to   = End_Of(tok(2), IGLOO)
      nk = 0
      do k = 4, n
        e = index(tok(k), '=')
        if (e < 2) call Refuse('"'//trim(tok(k))//'" is not key=value')
        nk = nk + 1
        keys(nk) = tok(k)(1:e-1); values(nk) = tok(k)(e+1:)
      enddo
      k = findloc(keys(1:nk), 'birth-d', dim=1)
      if (k > 0) then
        read(values(k),*,iostat=e) c%d
        if (e /= 0 .or. .not. c%d > 0._R8) call Refuse('birth-d='//trim(values(k))//' is not a diameter > 0')
      endif
      c%law = Law_Setup( trim(tok(3)), keys(1:nk), values(1:nk), why )
      if (len(why) > 0) call Refuse(why)
      call Check_Route( c, IGLOO )
      if (c%from%at == AT_GAS) c%gas = Donor_Of(c%from%id)
      allocate(c%blk(size(MOSE_domain%blk)), c%ask(size(MOSE_domain%blk)), c%got(size(MOSE_domain%blk)))
      do b = 1, size(MOSE_domain%blk)
        associate (d => MOSE_domain%blk(b)%dim)
        allocate(c%blk(b)%g(0:np+1, d(1), d(2), d(3)), source=0._R8)
        allocate(c%ask(b)%g(5, d(1), d(2), d(3)), source=0._R8)
        allocate(c%got(b)%g(5, d(1), d(2), d(3)), source=0._R8)
        end associate
      enddo
      call Append_Channel( c )
      write(*,'(A)') ' [MI2] channel '//trim(c%name)//': '//trim(SOLVER(c%from%at))//' '//trim(c%from%name)//' -> '// &
        trim(SOLVER(c%to%at))//' '//trim(c%to%name)//', law '//trim(c%law%name)// &
        trim(merge(' (born as new drops)', ' (absorbed)         ', c%d > 0._R8))
      write(*,'(A,ES15.7,A,ES15.7,A)') '       datum offsets: donor ', c%from%dh, ', receiver ', c%to%dh, ' J/kg'
    enddo
    lawsOn = size(ch) > 0

  contains

    subroutine Refuse ( what )
      character(len=*), intent(in) :: what
      write(*,'(A)') E_//trim(c%name)//': '//what
      error stop 1
    end subroutine Refuse

    !> The index in donor of gas species id, which one more channel takes (its parts opened at 1).
    integer function Donor_Of ( id ) result(n)
      integer, intent(in) :: id
      type(donor_t) :: new
      integer :: b
      do n = 1, size(donor)
        if (donor(n)%id == id) exit
      enddo
      if (n > size(donor)) then
        new%id = id
        allocate(new%blk(size(MOSE_domain%blk)))
        do b = 1, size(MOSE_domain%blk)
          associate (d => MOSE_domain%blk(b)%dim)
          allocate(new%blk(b)%g(TIME, d(1), d(2), d(3)), source=0._R8)
          end associate
          new%blk(b)%g([NOW, MEAN, NOW+KINDS, MEAN+KINDS],:,:,:) = 1._R8
        enddo
        call Append_Donor( new )
      endif
      donor(n)%n = donor(n)%n + 1
    end function Donor_Of

    !> The end named t (gas:<species>, ICE:<material>, IGLOO:<material>).
    function End_Of ( t, IGLOO ) result(x)
      use FLINT_Lib_Thermodynamic, only: ns, species_names
      use ICE_Global_m,            only: ngroups, mat_of
      use ICE_Config_Types_m,      only: ICE_condensed => obj_condensed
      use IGLOO_Mod_Exchange,      only: material_id
      use hydraMI2_Config_Types_m, only: hydra_MI2_obj
      character(len=*), intent(in) :: t
      type(obj_IGLOO),  intent(in) :: IGLOO
      type(end_t) :: x
      integer :: col, s, g

      col = index(t, ':')
      if (col < 2) call Refuse('"'//trim(t)//'" is not gas:<species>, ICE:<material> or IGLOO:<material>')
      x%name = t(col+1:)
      select case (t(1:col-1))
      case ('gas')
        x%at = AT_GAS
        do s = 1, ns
          if (trim(adjustl(species_names(s))) == trim(x%name)) x%id = s
        enddo
        if (x%id == 0) call Refuse(trim(x%name)//' is not a species of the gas')
      case ('ICE')
        x%at = AT_ICE
        if (.not. hydra_MI2_obj%run_ICE) call Refuse(trim(t)//': ICE is not run')
        do g = 1, ngroups
          if (trim(ICE_condensed(mat_of(g))%name) /= trim(x%name)) cycle
          if (x%id > 0) call Refuse(trim(x%name)//' has several ICE families: a channel goes to one')
          x%id = g; x%mat = mat_of(g)
        enddo
        if (x%id == 0) call Refuse(trim(x%name)//' has no ICE family')
      case ('IGLOO')
        x%at = AT_IGLOO
        if (.not. hydra_MI2_obj%run_IGLOO) call Refuse(trim(t)//': IGLOO is not run')
        x%id = material_id(IGLOO, x%name)
        if (x%id == 0) call Refuse(trim(x%name)//' is not an IGLOO material')
      case default
        call Refuse('"'//trim(t)//'" names no solver: gas, ICE or IGLOO')
      end select
    end function End_Of

    !> The routes the coupler moves, the law's needs, and each condensed end's datum offset.
    subroutine Check_Route ( c, IGLOO )
      use hydraMI2_Config_Types_m, only: hydra_MI2_obj, IGLOO_EULER
      use hydraMI2_Mod_Coupling,   only: handRates
      use ICE_Global_m,            only: solid_of
      type(law_channel_t), intent(inout) :: c
      type(obj_IGLOO),     intent(in)    :: IGLOO
      if (c%to%at == AT_GAS) call Refuse('a channel ends in ICE or IGLOO: the gas receives a condensed mass through '// &
                                         'the reaction of its process (the coupling file)')
      if (c%from%at == c%to%at) call Refuse('a channel joins two solvers')
      if (c%law%needsDonor .and. c%from%at == AT_IGLOO) &
        call Refuse('the law '//trim(c%law%name)//' needs the donor''s mass in a cell, which IGLOO does not give')
      ! a channel hands its mass on as one liquid: the temperature it finds from the energy of any other drop is wrong
      if (c%from%at == AT_IGLOO) then
        if (IGLOO%material(c%from%id)%carryShare > 0._R8 .or. IGLOO%material(c%from%id)%carryLaw > 0) &
          call Refuse('IGLOO''s '//trim(c%from%name)//' carries a second material: a channel moves one material, '// &
                      'not drops that hold two')
        if (IGLOO%material(c%from%id)%solidSelect > 0) &
          call Refuse('IGLOO''s '//trim(c%from%name)//' solidifies: a channel moves liquid drops, not frozen ones')
      endif
      if (Lagged(c) .and. any(hydra_MI2_obj%IGLOO_coupling == IGLOO_EULER)) call Refuse(NEEDS_SOURCES)
      if (hydra_MI2_obj%relaxation .and. Has_IGLOO(c)) &
        call Refuse('relaxation = true blends two sweeps of IGLOO''s sources, and a channel''s books are not blended')
      if (c%to%at == AT_ICE .and. c%d == 0._R8) then
        if (solid_of(c%to%id)) call Refuse('the ICE family of '//trim(c%to%name)//' solidifies: an absorbed mass '// &
                                           'would change its solid fraction (give birth-d: new drops)')
      endif
      if (c%from%at /= AT_GAS) c%from%dh = Offset(c%from, IGLOO)
      c%to%dh = Offset(c%to, IGLOO)
      ! a rate in force over the steps of two time-accurate solvers would not be the same amount at the two ends
      if ((c%from%at == AT_ICE .or. c%to%at == AT_ICE) .and. .not. handRates) &
        call Refuse('a channel with an ICE end needs a steady MOSE or ICE (time-accurate = false): its rate is per '// &
                    'second, and a time-accurate run would need the amount of each step')
    end subroutine Check_Route

    !> A condensed end's datum offset: the material's formation enthalpy (of the coupling file) less the energy its
    !  solver credits it at T_datum_ref.
    real(R8) function Offset ( x, IGLOO )
      use hydraMI2_Chemistry,      only: Formation_Enthalpy, T_datum_ref
      use hydraMI2_Config_Types_m, only: hydra_MI2_obj
      use IGLOO_Mod_Exchange,      only: absorption_packet
      use ICE_Mod_Exchange,        only: ICE_absorption_packet => absorption_packet
      type(end_t),     intent(in) :: x
      type(obj_IGLOO), intent(in) :: IGLOO
      real(R8) :: h, pk(5)
      Offset = 0._R8
      if (.not. Formation_Enthalpy(x%name, h)) &
        call Refuse(trim(x%name)//' has no formation enthalpy in the coupling files (no reaction names it): the coupler '// &
                    'cannot book its energy against the gas''s')
      if (.not. hydra_MI2_obj%datum_correction) return
      if (x%at == AT_ICE) then
        pk = ICE_absorption_packet(x%id, 1._R8, [0._R8, 0._R8, 0._R8], T_datum_ref)
      else
        pk = absorption_packet(IGLOO, x%id, 1._R8, [0._R8, 0._R8, 0._R8], T_datum_ref)
      endif
      Offset = h - pk(5)
    end function Offset

  end subroutine Read_Law_Channels


  !> ch and donor grow one element at a time, copied element by element: ifx builds a wrong copy of an array constructor
  !  ([ch, c]) whose elements hold allocatables in allocatables, and the run stops at the first use of the books.
  subroutine Append_Channel ( c )
    type(law_channel_t), intent(in) :: c
    type(law_channel_t), allocatable :: t(:)
    integer :: m
    allocate(t(size(ch)+1))
    do m = 1, size(ch)
      t(m) = ch(m)
    enddo
    t(size(t)) = c
    call move_alloc(t, ch)
  end subroutine Append_Channel

  subroutine Append_Donor ( d )
    type(donor_t), intent(in) :: d
    type(donor_t), allocatable :: t(:)
    integer :: m
    allocate(t(size(donor)+1))
    do m = 1, size(donor)
      t(m) = donor(m)
    enddo
    t(size(t)) = d
    call move_alloc(t, donor)
  end subroutine Append_Donor


  ! ---------------------------------------------------------------------------------------------
  ! Per coupling step, outside any parallel region
  ! ---------------------------------------------------------------------------------------------

  !> Before MOSE's block: every ICE family's and IGLOO's imports cleared (the generated mass adds its own after the
  !  block); then each channel's rate on the state the step starts from, cell by cell:
  !    gas -> ICE     booked now; ICE takes it in after the block (Law_After_MOSE)
  !    gas -> IGLOO   IGLOO is offered it, what it takes booked after its sweep; born: booked now, born after the block
  !    ICE -> IGLOO   IGLOO is offered it at the drops' state (or born now, ICE giving it up now: booked now)
  !    IGLOO -> ICE   IGLOO is asked to give it up; what it gives goes to ICE after its sweep
  !  A cell whose receiver must hold drops to take a mass in (ICE absorption) and holds none moves nothing. On a
  !  cut-overlap mesh only the cells the coupler counts move a mass, each for the volume it stands for (cutVol): a
  !  merged pair at its holder, which ICE spreads over the pair per unit volume and IGLOO holds as the pair's; a retired
  !  cell nothing.
  !  sweeps: IGLOO makes a sweep in this step; if not, the channels with an IGLOO end keep what its last one moved.
  !  Stops on an IGLOO-coupling = euler that input.ini, read again, sets where IGLOO absorbs or gives up mass.
  subroutine Law_Step_Start ( MOSE_domain, ICE_sim, IGLOO, sweeps )
    use MOSE_Advanced_Types_m,   only: MOSE_domain_type
    use MOSE_Global_m,           only: nsc, np
    use ICE_Advanced_Types_m,    only: ICE_simulation_type
    use ICE_Global_m,            only: ngroups, nbase, rho_empty
    use ICE_Mod_Exchange,        only: ICE_clear => clear_import_rates, ICE_packet => absorption_packet
    use IGLOO_module,            only: obj_IGLOO
    use IGLOO_Mod_Exchange,      only: IGLOO_clear => clear_import_rates, add_absorption_rate, add_removal_rate, &
                                       add_birth_rate, absorption_packet
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj, IGLOO_EULER
    use hydraMI2_Mod_Coupling,   only: Gas_State_From_Prim, cutOn, cutVol
    use hydraMI2_Laws,           only: Law_Rate
    implicit none
    type(MOSE_domain_type),    intent(in)    :: MOSE_domain
    type(ICE_simulation_type), intent(inout) :: ICE_sim
    type(obj_IGLOO),           intent(inout) :: IGLOO
    logical,                   intent(in)    :: sweeps
    character(len=:), allocatable :: why
    type(law_cell_t) :: s
    real(R8) :: rhoi(nsc), R, gam, mu, kappa, rate, most, u(3), T, vol, dt
    integer  :: n, b, i, j, k, g

    do n = 1, size(ch)
      if (Lagged(ch(n)) .and. any(hydra_MI2_obj%IGLOO_coupling == IGLOO_EULER)) call Stop_If( trim(ch(n)%name)//': '//NEEDS_SOURCES )
    enddo

    if (hydra_MI2_obj%run_ICE) then
      do g = 1, ngroups
        call ICE_clear( ICE_sim%domain(1), g )
      enddo
    endif
    if (hydra_MI2_obj%run_IGLOO) call IGLOO_clear( IGLOO )

    nIter = 0
    do n = 1, size(donor)
      do b = 1, size(donor(n)%blk)
        donor(n)%blk(b)%g([NOW, MEAN, NOW+KINDS, MEAN+KINDS],:,:,:) = 1._R8
        donor(n)%blk(b)%g([LOST, LOST+KINDS, TIME],:,:,:)           = 0._R8
      enddo
    enddo

    do n = 1, size(ch)
      ch(n)%kept = Has_IGLOO(ch(n)) .and. (Lagged(ch(n)) .or. .not. sweeps)
      if (Has_IGLOO(ch(n)) .and. .not. sweeps) then
        call Hold( ch(n), ICE_sim, IGLOO )
        cycle
      endif
      associate (c => ch(n))
      c%short = 0._R8
      do b = 1, size(MOSE_domain%blk)
        c%ask(b)%g = 0._R8
        if (.not. Lagged(c)) then
          c%blk(b)%g = 0._R8
          c%got(b)%g = 0._R8
        endif
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          vol = MOSE_domain%blk(b)%vol(i,j,k)
          if (cutOn) then
            vol = cutVol(b)%v(i,j,k)
            if (vol == 0._R8) cycle
          endif
          call Gas_State_From_Prim( MOSE_domain%blk(b)%P(:,i,j,k), rhoi, s%u, s%rho, R, gam, s%T, mu, kappa )
          s%p   = MOSE_domain%blk(b)%P(np,i,j,k)
          s%vol = vol
          s%donor = -1._R8; s%receiver = -1._R8
          if (c%from%at == AT_GAS) s%donor = rhoi(c%from%id)
          if (c%from%at == AT_ICE) s%donor = ICE_sim%domain(1)%blk(b)%cond_phase(c%from%id)%prim(1,i,j,k)
          if (c%to%at == AT_ICE)   s%receiver = ICE_sim%domain(1)%blk(b)%cond_phase(c%to%id)%prim(1,i,j,k)
          rate = Law_Rate( c%law, s )
          if (.not. rate > 0._R8) cycle
          ! ICE absorbs only into drops it holds
          if (c%to%at == AT_ICE .and. c%d == 0._R8 .and. .not. s%receiver > rho_empty) cycle
          ! the state the mass leaves at: the gas's, or the ICE drops'
          u = s%u; T = s%T
          if (c%from%at == AT_ICE) then
            if (.not. s%donor > rho_empty) cycle
            u = ICE_sim%domain(1)%blk(b)%cond_phase(c%from%id)%prim(2:4,i,j,k)
            T = ICE_sim%domain(1)%blk(b)%cond_phase(c%from%id)%prim(nbase(c%from%id)-1,i,j,k)
          endif

          if (c%from%at == AT_IGLOO) then
            ! IGLOO gives up its share in its sweep (Law_After_IGLOO)
            c%ask(b)%g(1,i,j,k) = rate*vol
            call add_removal_rate( IGLOO, c%from%id, b, i, j, k, rate*vol, why )
            call Stop_If( why )
          elseif (c%to%at == AT_IGLOO .and. c%d == 0._R8) then
            ! IGLOO takes its share in its sweep, before the gas gives it: no more than an iteration can give (its
            ! step is 0 until MOSE has computed one; IGLOO's first sweep absorbs nothing)
            if (c%gas > 0) then
              dt = MOSE_domain%blk(b)%dtlocal(i,j,k)
              if (dt > 0._R8) then
                most = GIVE*max(s%donor, 0._R8)/(dt*donor(c%gas)%n)
                if (rate > most) then
                  rate = most
                  nLawLimited = nLawLimited + 1
                  if (.not. rate > 0._R8) cycle
                endif
              endif
            endif
            c%ask(b)%g(:,i,j,k) = absorption_packet( IGLOO, c%to%id, rate*vol, u, T )
            call add_absorption_rate( IGLOO, c%to%id, b, i, j, k, c%ask(b)%g(:,i,j,k), why )
            call Stop_If( why )
          else
            c%ask(b)%g(:,i,j,k) = [rate, u, T]
            if (c%to%at == AT_ICE) then
              call Book( c, b, i, j, k, -rate, -ICE_packet(c%to%id, rate, u, T), -c%to%dh*rate, rate )
            else
              c%got(b)%g(:,i,j,k) = absorption_packet( IGLOO, c%to%id, rate, u, T )
              if (c%from%at == AT_ICE) then
                call add_birth_rate( IGLOO, c%to%id, b, i, j, k, rate*vol, u, T, c%d, why )
                call Stop_If( why )
              endif
              call Settle( c, ICE_sim, IGLOO, b, i, j, k, vol )
            endif
          endif
        enddo; enddo; enddo
      enddo
      call Warn_Short( c )
      end associate
    enddo

  end subroutine Law_Step_Start


  !> After a MOSE iteration on the level MOSE_domain: for each gas donor, what it could not give of what the channels
  !  asked (1 - NOW), times the iteration's step, added to the block's sums, cell by cell of the finest grid. Outside
  !  any parallel region.
  subroutine Law_After_Iteration ( MOSE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    real(R8) :: dt
    integer  :: n, b, i, j, k, r(3), p(3)

    do n = 1, size(donor)
      do b = 1, size(MOSE_domain%blk)
        associate (f => donor(n)%blk(b)%g)
        r = [size(f, 2), size(f, 3), size(f, 4)] / MOSE_domain%blk(b)%dim(1:3)
        do k = 1, size(f, 4)
        do j = 1, size(f, 3)
        do i = 1, size(f, 2)
          p  = ([i, j, k] - 1)/r + 1
          dt = MOSE_domain%blk(b)%dtlocal(p(1),p(2),p(3))
          f([LOST, LOST+KINDS],i,j,k) = f([LOST, LOST+KINDS],i,j,k) + (1._R8 - f([NOW, NOW+KINDS],i,j,k))*dt
          f(TIME,i,j,k) = f(TIME,i,j,k) + dt
          if (any(f([NOW, NOW+KINDS],i,j,k) < 1._R8)) nLawLimited = nLawLimited + 1
          ! the other kind is looked at only where the kept got less than they asked
          if (f(NOW,i,j,k) < 1._R8) then
            if (Others_Ask( n, b, i, j, k )) then
              nKeptShort = nKeptShort + 1
              if (f(NOW+KINDS,i,j,k) > 0._R8) nKeptShortServed = nKeptShortServed + 1
            endif
          endif
        enddo; enddo; enddo
        end associate
      enddo
    enddo
    nIter   = nIter + 1
    limited = .false.

  end subroutine Law_After_Iteration


  !> After MOSE's block, before IGLOO's and ICE's steps: the part the gas gave of what the channels asked (its mean over
  !  the block; on the gas as it is when MOSE made no iteration), and what ICE takes in and what is born in IGLOO
  !  (when it sweeps in this step), cut to it. IGLOO already holds what the other channels moved: what the gas could not
  !  give of it is short. On a cut-overlap mesh the cells the coupler counts, each for the volume it stands for
  !  (cutVol: a merged pair's at its holder). Outside any parallel region.
  subroutine Law_After_MOSE ( MOSE_domain, ICE_sim, IGLOO )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: np
    use ICE_Advanced_Types_m,  only: ICE_simulation_type
    use IGLOO_module,          only: obj_IGLOO
    use IGLOO_Mod_Exchange,    only: add_birth_rate
    use hydraMI2_Mod_Coupling, only: Evaluate_Gas_Once, cutOn, cutVol
    implicit none
    type(MOSE_domain_type),    intent(inout) :: MOSE_domain
    type(ICE_simulation_type), intent(inout) :: ICE_sim
    type(obj_IGLOO),           intent(inout) :: IGLOO
    character(len=:), allocatable :: why
    real(R8) :: f, m, vol, a(5), pk(5)
    integer  :: n, b, i, j, k, q

    if (size(donor) == 0) return
    if (nIter == 0) then
      ! the step an iteration would make
      call Evaluate_Gas_Once( MOSE_domain )
      call Limit_Donors( MOSE_domain )
    endif
    do n = 1, size(donor)
      do b = 1, size(donor(n)%blk)
        associate (g => donor(n)%blk(b)%g)
        do q = 0, KINDS, KINDS
          if (nIter == 0) then
            g(MEAN+q,:,:,:) = g(NOW+q,:,:,:)
          else
            where (g(TIME,:,:,:) > 0._R8) g(MEAN+q,:,:,:) = 1._R8 - g(LOST+q,:,:,:)/g(TIME,:,:,:)
          endif
        enddo
        end associate
      enddo
    enddo

    do n = 1, size(ch)
      associate (c => ch(n))
      if (c%gas == 0) cycle
      c%short = 0._R8
      do b = 1, size(MOSE_domain%blk)
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          f   = Part( c, MEAN, b, i, j, k )
          vol = MOSE_domain%blk(b)%vol(i,j,k)
          if (cutOn) then
            vol = cutVol(b)%v(i,j,k)
            if (vol == 0._R8) cycle
          endif
          if (c%kept) then
            if (nIter > 0) c%short = c%short + (1._R8 - f)*c%blk(b)%g(np+1,i,j,k)*vol
            cycle
          endif
          a = c%ask(b)%g(:,i,j,k)
          m = a(1)*f
          if (.not. m > 0._R8) then
            c%got(b)%g(:,i,j,k) = 0._R8
            cycle
          endif
          if (c%to%at == AT_ICE) then
            call ICE_Take( c, ICE_sim%domain(1)%blk(b), i, j, k, m, a(2:4), a(5), pk, why )
          else
            call add_birth_rate( IGLOO, c%to%id, b, i, j, k, m*vol, a(2:4), a(5), c%d, why )
            c%got(b)%g(:,i,j,k) = c%got(b)%g(:,i,j,k)*f
          endif
          call Stop_If( why )
        enddo; enddo; enddo
      enddo
      call Warn_Short( c )
      end associate
    enddo

  end subroutine Law_After_MOSE


  !> After IGLOO's sweep: what it took in and gave up for each channel, cell by cell (its share of exchange_rate's
  !  absorbed and removed, the cell's [kg/s, N, W]). gas -> IGLOO: the gas loses it; ICE -> IGLOO: ICE gives up the same
  !  mass at its drops' state; IGLOO -> ICE: ICE takes in what IGLOO gave, at its state. Booked. On a cut-overlap mesh
  !  the cells the coupler counts, per unit of the volume each stands for (IGLOO reports a merged pair's at its holder).
  !  Then the channel's mass of the sweep for the report (igloo): the same shares summed over every cell as IGLOO
  !  returns them, before any volume.
  subroutine Law_After_IGLOO ( MOSE_domain, ICE_sim, IGLOO )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use ICE_Advanced_Types_m,  only: ICE_simulation_type
    use IGLOO_module,          only: obj_IGLOO
    use IGLOO_Mod_Exchange,    only: exchange_t, exchange_rate
    use hydraMI2_Mod_Coupling, only: cutOn, cutVol
    implicit none
    type(MOSE_domain_type),    intent(in)    :: MOSE_domain
    type(ICE_simulation_type), intent(inout) :: ICE_sim
    type(obj_IGLOO),           intent(in)    :: IGLOO
    type(exchange_t) :: x
    real(R8) :: vol, a(5)
    integer  :: n, b, i, j, k

    do n = 1, size(ch)
      associate (c => ch(n))
      if (.not. Lagged(c)) cycle
      c%short = 0._R8
      do b = 1, size(MOSE_domain%blk)
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          vol = MOSE_domain%blk(b)%vol(i,j,k)
          if (cutOn) then
            vol = cutVol(b)%v(i,j,k)
            if (vol == 0._R8) cycle
          endif
          if (c%to%at == AT_IGLOO) then
            x = exchange_rate( IGLOO, c%to%id, b, i, j, k )
            c%got(b)%g(:,i,j,k) = Share_Of( n, b, i, j, k, x%absorbed )/vol
          else
            x = exchange_rate( IGLOO, c%from%id, b, i, j, k )
            c%got(b)%g(:,i,j,k) = Share_Of( n, b, i, j, k, x%removed )/vol
          endif
          call Settle( c, ICE_sim, IGLOO, b, i, j, k, vol )
        enddo; enddo; enddo
      enddo
      call Warn_Short( c )
      c%igloo = 0._R8
      do b = 1, size(MOSE_domain%blk)
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          if (c%to%at == AT_IGLOO) then
            x = exchange_rate( IGLOO, c%to%id, b, i, j, k )
            a = Share_Of( n, b, i, j, k, x%absorbed )
          else
            x = exchange_rate( IGLOO, c%from%id, b, i, j, k )
            a = Share_Of( n, b, i, j, k, x%removed )
          endif
          c%igloo = c%igloo + a(1)
        enddo; enddo; enddo
      enddo
      end associate
    enddo

  end subroutine Law_After_IGLOO


  !> A step in which IGLOO makes no sweep: what its last one moved through channel c (got) stays in force, at ICE's end
  !  too, and in the gas's books on ICE's present state. Nothing before IGLOO's first sweep. On a cut-overlap mesh (one
  !  grid level) the cells the coupler counts, each for the volume it stands for.
  subroutine Hold ( c, ICE_sim, IGLOO )
    use ICE_Advanced_Types_m,  only: ICE_simulation_type
    use IGLOO_module,          only: obj_IGLOO
    use hydraMI2_Mod_Coupling, only: cutOn, cutVol
    implicit none
    type(law_channel_t),       intent(inout) :: c
    type(ICE_simulation_type), intent(inout) :: ICE_sim
    type(obj_IGLOO),           intent(in)    :: IGLOO
    integer :: b, i, j, k

    c%short = 0._R8
    if (cutOn) then
      do b = 1, size(c%got)
        do k = 1, size(c%got(b)%g, 4)
        do j = 1, size(c%got(b)%g, 3)
        do i = 1, size(c%got(b)%g, 2)
          if (cutVol(b)%v(i,j,k) == 0._R8) cycle
          call Settle( c, ICE_sim, IGLOO, b, i, j, k, cutVol(b)%v(i,j,k) )
        enddo; enddo; enddo
      enddo
      call Warn_Short( c )
      return
    endif
    do b = 1, size(c%got)
      do k = 1, size(c%got(b)%g, 4)
      do j = 1, size(c%got(b)%g, 3)
      do i = 1, size(c%got(b)%g, 2)
        call Settle( c, ICE_sim, IGLOO, b, i, j, k, volFine(b)%g(1,i,j,k) )
      enddo; enddo; enddo
    enddo
    call Warn_Short( c )

  end subroutine Hold


  !> Channel c with an IGLOO end, in cell (i,j,k) of block b of volume vol: the other end of what IGLOO took or gave
  !  (got), and the gas's books made again from it. When ICE holds no drops to give the mass up or to take it in, the
  !  channel moves nothing there and the mass is short.
  subroutine Settle ( c, ICE_sim, IGLOO, b, i, j, k, vol )
    use ICE_Advanced_Types_m, only: ICE_simulation_type
    use ICE_Mod_Exchange,     only: ICE_remove => add_removal_rate
    use IGLOO_module,         only: obj_IGLOO
    implicit none
    type(law_channel_t),       intent(inout) :: c
    type(ICE_simulation_type), intent(inout) :: ICE_sim
    type(obj_IGLOO),           intent(in)    :: IGLOO
    integer,                   intent(in)    :: b, i, j, k
    real(R8),                  intent(in)    :: vol
    character(len=:), allocatable :: why
    real(R8) :: a(5), m, u(3), T, taken(6), pk(5)

    c%blk(b)%g(:,i,j,k) = 0._R8
    a = c%got(b)%g(:,i,j,k)
    m = a(1)
    if (.not. m > 0._R8) return
    why = ''
    select case (c%from%at)
    case (AT_GAS)
      call Book( c, b, i, j, k, -m, -a, -c%to%dh*m, m )
    case (AT_ICE)
      call ICE_remove( ICE_sim%domain(1)%blk(b), c%from%id, i, j, k, m, taken, why )
      if (len(why) == 0) call Book( c, b, i, j, k, 0._R8, taken(1:5) - a, (c%from%dh - c%to%dh)*m, m )
    case (AT_IGLOO)
      u = a(2:4)/m
      T = IGLOO_Temperature( IGLOO, c%from%id, a(5)/m - 0.5_R8*dot_product(u, u) )
      call ICE_Take( c, ICE_sim%domain(1)%blk(b), i, j, k, m, u, T, pk, why )
      if (len(why) == 0) call Book( c, b, i, j, k, 0._R8, a - pk, (c%from%dh - c%to%dh)*m, m )
    end select
    if (len(why) > 0) c%short = c%short + m*vol

  end subroutine Settle


  !> Channel n's part of total, what IGLOO reports for its material in a cell (absorbed, or removed), which the
  !  channels that asked the same of it there share as they asked. Of a removal, the same part of the mass, momentum and
  !  energy (whole drops left at one state). Of an absorption, its own offer times the part of the offers IGLOO took
  !  (each offer arrives with its own velocity and energy), and the rest of the momentum and energy as the mass.
  function Share_Of ( n, b, i, j, k, total ) result(a)
    integer,  intent(in) :: n, b, i, j, k
    real(R8), intent(in) :: total(5)
    real(R8) :: a(5), mine(5), all_(5), w
    integer  :: q, asked

    a    = 0._R8
    mine = ch(n)%ask(b)%g(:,i,j,k)
    if (.not. mine(1) > 0._R8) return
    all_  = 0._R8
    asked = 0
    do q = 1, size(ch)
      if (.not. Lagged(ch(q))) cycle
      if (ch(n)%from%at == AT_IGLOO) then
        if (ch(q)%from%at /= AT_IGLOO .or. ch(q)%from%id /= ch(n)%from%id) cycle
      else
        if (ch(q)%to%at /= AT_IGLOO .or. ch(q)%to%id /= ch(n)%to%id) cycle
      endif
      if (.not. ch(q)%ask(b)%g(1,i,j,k) > 0._R8) cycle
      all_  = all_ + ch(q)%ask(b)%g(:,i,j,k)
      asked = asked + 1
    enddo
    if (asked == 1) then
      a = total
      return
    endif
    w = mine(1)/all_(1)
    a = w*total
    if (ch(n)%to%at == AT_IGLOO) a(2:5) = a(2:5) + (mine(2:5) - w*all_(2:5))*(total(1)/all_(1))

  end function Share_Of


  !> A channel of gas donor n that is not kept takes the donor's species in cell (i,j,k) of block b of the finest grid.
  pure logical function Others_Ask ( n, b, i, j, k )
    integer, intent(in) :: n, b, i, j, k
    integer :: q
    Others_Ask = .false.
    do q = 1, size(ch)
      if (ch(q)%gas /= n .or. ch(q)%kept) cycle
      if (ch(q)%blk(b)%g(donor(n)%id,i,j,k) < 0._R8) Others_Ask = .true.
    enddo
  end function Others_Ask


  !> The part (what: NOW or MEAN, of c's kind) of channel c's books that the gas gives in cell (i,j,k) of block b of
  !  the finest grid: 1 when the gas is not its donor.
  pure real(R8) function Part ( c, what, b, i, j, k )
    type(law_channel_t), intent(in) :: c
    integer,             intent(in) :: what, b, i, j, k
    Part = 1._R8
    if (c%gas > 0) Part = donor(c%gas)%blk(b)%g(what + merge(0, KINDS, c%kept),i,j,k)
  end function Part


  !> For each gas donor and cell of MOSE_domain (a coarse cell holds its sub-cells' books), NOW: 1, or what brings the
  !  mass the channels take in an iteration down to the part GIVE of what the cell holds; the kept channels first, the
  !  others of what those leave. dtlocal = 0: 1. Outside a parallel region, or inside one (orphaned !$OMP DO).
  subroutine Limit_Donors ( MOSE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    integer  :: n, q, b, i, j, k, kind, r(3), lo(3), hi(3)
    real(R8) :: take, held, f

    do n = 1, size(donor)
      do b = 1, size(MOSE_domain%blk)
        r = [size(volFine(b)%g, 2), size(volFine(b)%g, 3), size(volFine(b)%g, 4)] / MOSE_domain%blk(b)%dim(1:3)
        !$OMP DO COLLAPSE(3) PRIVATE(i,j,k,q,kind,lo,hi,take,held,f)
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          lo = ([i, j, k] - 1)*r + 1
          hi = [i, j, k]*r
          held = GIVE*max(MOSE_domain%blk(b)%P(donor(n)%id,i,j,k), 0._R8)*MOSE_domain%blk(b)%vol(i,j,k)
          do kind = 0, KINDS, KINDS
            take = 0._R8
            do q = 1, size(ch)
              if (ch(q)%gas /= n .or. (ch(q)%kept .neqv. kind == 0)) cycle
              take = take - sum( ch(q)%blk(b)%g(donor(n)%id, lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)) &
                                 *volFine(b)%g(1, lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)) )
            enddo
            take = take*MOSE_domain%blk(b)%dtlocal(i,j,k)
            ! a kind that is cut takes all the cell gives: nothing is left for the next
            if (take > held) then
              f    = held/take
              held = 0._R8
            else
              f    = 1._R8
              held = held - take
            endif
            donor(n)%blk(b)%g(NOW+kind, lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)) = f
          enddo
        enddo; enddo; enddo
        !$OMP END DO
      enddo
    enddo

  end subroutine Limit_Donors


  !> Once per channel: the two ends of c moved different masses (short), and why.
  subroutine Warn_Short ( c )
    implicit none
    type(law_channel_t), intent(inout) :: c
    character(len=16) :: val

    if (c%warned .or. .not. c%short > 0._R8) return
    c%warned = .true.
    write(val,'(ES10.3)') c%short
    if (c%gas > 0) then
      write(*,'(A)') ' [WARNING] MI2: [MI2-Channels] '//trim(c%name)//': IGLOO took in more '//trim(c%from%name)// &
        ' than the gas could give ('//trim(adjustl(val))//' kg/s without a donor): lower the rate of the law, or '// &
        'MOSE-iter. Said once'
    else
      write(*,'(A)') ' [WARNING] MI2: [MI2-Channels] '//trim(c%name)//': ICE holds no drops where IGLOO''s last sweep '// &
        'moved a mass, which is left out ('//trim(adjustl(val))//' kg/s): run IGLOO in this cycle (IGLOO-coupling = sources). '// &
        'Said once'
    endif

  end subroutine Warn_Short


  !> Channel c has an end in IGLOO.
  pure logical function Has_IGLOO ( c )
    type(law_channel_t), intent(in) :: c
    Has_IGLOO = c%from%at == AT_IGLOO .or. c%to%at == AT_IGLOO
  end function Has_IGLOO


  !> Channel c follows what IGLOO reports after its sweep (IGLOO absorbs, or gives up): its books are made after the
  !  sweep and kept until the next one, the books of IGLOO's sources in force.
  pure logical function Lagged ( c )
    type(law_channel_t), intent(in) :: c
    Lagged = (c%to%at == AT_IGLOO .and. c%d == 0._R8) .or. c%from%at == AT_IGLOO
  end function Lagged


  !> ICE family c%to%id of cell (i,j,k) takes in m [kg/(m^3 s)] at (u, T): absorbed, or born at c%d. pk: its packet.
  !  why is empty when it is taken, else it says why not, and nothing is.
  subroutine ICE_Take ( c, blk, i, j, k, m, u, T, pk, why )
    use ICE_Advanced_Types_m, only: ICE_block_type
    use ICE_Mod_Exchange,     only: absorption_packet, add_absorption_rate, birth_packet, add_birth_rate
    implicit none
    type(law_channel_t),  intent(in)    :: c
    type(ICE_block_type), intent(inout) :: blk
    integer,              intent(in)    :: i, j, k
    real(R8),             intent(in)    :: m, u(3), T
    real(R8),                      intent(out) :: pk(5)
    character(len=:), allocatable, intent(out) :: why
    real(R8) :: bp(6)

    why = ''
    if (c%d > 0._R8) then
      bp = birth_packet( c%to%id, m, u, T, c%d )
      call add_birth_rate( blk, c%to%id, i, j, k, bp )
      pk = bp(1:5)
    else
      pk = absorption_packet( c%to%id, m, u, T )
      call add_absorption_rate( blk, c%to%id, i, j, k, pk, why )
    endif

  end subroutine ICE_Take


  !> The temperature of IGLOO material mat whose enthalpy, on its datum, is h [J/kg]: cp T + hOff, or its table.
  real(R8) function IGLOO_Temperature ( IGLOO, mat, h ) result(T)
    use IGLOO_module, only: obj_IGLOO
    implicit none
    type(obj_IGLOO), intent(in) :: IGLOO
    integer,         intent(in) :: mat
    real(R8),        intent(in) :: h
    integer :: it

    associate (p => IGLOO%material(mat))
    if (.not. p%cpVariable) then
      T = (h - p%hOff)/p%cp
      return
    endif
    ! the table holds h at every integer kelvin: the last row below h, then linear within it
    it = lbound(p%hTab, 1)
    do while (it < ubound(p%hTab, 1) - 1 .and. p%hTab(it+1) <= h)
      it = it + 1
    enddo
    T = real(it, R8) + (h - p%hTab(it))/(p%hTab(it+1) - p%hTab(it))
    end associate

  end function IGLOO_Temperature


  !> Book what the gas gains in cell (i,j,k) of block b from channel c, per unit volume and time: the donor species'
  !  mass dmass (a gas donor), momentum and energy pk(2:5), the datum part datum (added to the energy too); and the
  !  mass the channel moved there.
  subroutine Book ( c, b, i, j, k, dmass, pk, datum, moved )
    use MOSE_Global_m, only: nu, nw, np
    implicit none
    type(law_channel_t), intent(inout) :: c
    integer,             intent(in)    :: b, i, j, k
    real(R8),            intent(in)    :: dmass, pk(5), datum, moved

    if (c%from%at == AT_GAS) c%blk(b)%g(c%from%id,i,j,k) = c%blk(b)%g(c%from%id,i,j,k) + dmass
    c%blk(b)%g(nu:nw,i,j,k) = c%blk(b)%g(nu:nw,i,j,k) + pk(2:4)
    c%blk(b)%g(np,i,j,k)    = c%blk(b)%g(np,i,j,k) + pk(5) + datum
    c%blk(b)%g(0,i,j,k)     = c%blk(b)%g(0,i,j,k) + datum
    c%blk(b)%g(np+1,i,j,k)  = c%blk(b)%g(np+1,i,j,k) + moved

  end subroutine Book


  subroutine Stop_If ( why )
    character(len=*), intent(in) :: why
    if (len(why) == 0) return
    write(*,'(A)') E_//why
    error stop 1
  end subroutine Stop_If


  ! ---------------------------------------------------------------------------------------------
  ! The books into MOSE, and summed for the report
  ! ---------------------------------------------------------------------------------------------

  !> MOSE's callback: each channel's books, cut to what the gas can give, into the residual (R = R - S), times the cell
  !  volume (on a cut-overlap mesh the volume it stands for, cutVol); on a coarse level (a start on MOSE's coarse grids)
  !  those of each coarse cell's sub-cells times their volume, summed. The cut (Limit_Donors) is found at an iteration's
  !  first residual and kept over its stages, so that over the iteration the gas gives the books times the cut times its
  !  step. asked (the report's probe): the books as they are.
  !  Inside MOSE's parallel region: orphaned !$OMP DO.
  subroutine LawxMOSE ( MOSE_domain, asked )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: np
    use hydraMI2_Mod_Coupling, only: cutOn, cutVol
    implicit none
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
    logical, optional,      intent(in)    :: asked
    integer  :: n, b, i, j, k, r(3), lo(3), hi(3), fi, fj, fk
    real(R8) :: s(np), f
    logical  :: cut

    cut = .true.
    if (present(asked)) cut = .not. asked
    ! every thread has read limited when one sets it: Limit_Donors ends with the barrier of its last !$OMP DO (one at
    ! least, with a donor)
    if (cut .and. size(donor) > 0 .and. .not. limited) then
      call Limit_Donors( MOSE_domain )
      !$OMP SINGLE
      limited = .true.
      !$OMP END SINGLE
    endif

    ! a cut-overlap mesh (one grid level): the books are 0 where the coupler counts no cell
    if (cutOn) then
      do n = 1, size(ch)
        do b = 1, size(MOSE_domain%blk)
          !$OMP DO COLLAPSE(3) PRIVATE(i,j,k,f)
          do k = 1, MOSE_domain%blk(b)%dim(3)
          do j = 1, MOSE_domain%blk(b)%dim(2)
          do i = 1, MOSE_domain%blk(b)%dim(1)
            if (cutVol(b)%v(i,j,k) == 0._R8) cycle
            f = 1._R8
            if (cut) f = Part( ch(n), NOW, b, i, j, k )
            MOSE_domain%blk(b)%R(1:np,i,j,k) = MOSE_domain%blk(b)%R(1:np,i,j,k) &
                                               - ch(n)%blk(b)%g(1:np,i,j,k)*f*cutVol(b)%v(i,j,k)
          enddo; enddo; enddo
          !$OMP END DO
        enddo
      enddo
      return
    endif

    do n = 1, size(ch)
      do b = 1, size(MOSE_domain%blk)
        if (MOSE_domain%mg_level == 1) then
          !$OMP DO COLLAPSE(3) PRIVATE(i,j,k,f)
          do k = 1, MOSE_domain%blk(b)%dim(3)
          do j = 1, MOSE_domain%blk(b)%dim(2)
          do i = 1, MOSE_domain%blk(b)%dim(1)
            f = 1._R8
            if (cut) f = Part( ch(n), NOW, b, i, j, k )
            MOSE_domain%blk(b)%R(1:np,i,j,k) = MOSE_domain%blk(b)%R(1:np,i,j,k) &
                                               - ch(n)%blk(b)%g(1:np,i,j,k)*f*MOSE_domain%blk(b)%vol(i,j,k)
          enddo; enddo; enddo
          !$OMP END DO
        else
          ! the sub-cells per coarse cell: the finest grid's cells (the books') over the level's
          r = [size(ch(n)%blk(b)%g, 2), size(ch(n)%blk(b)%g, 3), size(ch(n)%blk(b)%g, 4)] / MOSE_domain%blk(b)%dim
          !$OMP DO COLLAPSE(3) PRIVATE(i,j,k,lo,hi,fi,fj,fk,s,f)
          do k = 1, MOSE_domain%blk(b)%dim(3)
          do j = 1, MOSE_domain%blk(b)%dim(2)
          do i = 1, MOSE_domain%blk(b)%dim(1)
            lo = ([i, j, k] - 1)*r + 1
            hi = [i, j, k]*r
            s  = 0._R8
            do fk = lo(3), hi(3)
            do fj = lo(2), hi(2)
            do fi = lo(1), hi(1)
              f = 1._R8
              if (cut) f = Part( ch(n), NOW, b, fi, fj, fk )
              s = s + ch(n)%blk(b)%g(1:np,fi,fj,fk)*f*volFine(b)%g(1,fi,fj,fk)
            enddo; enddo; enddo
            MOSE_domain%blk(b)%R(1:np,i,j,k) = MOSE_domain%blk(b)%R(1:np,i,j,k) - s
          enddo; enddo; enddo
          !$OMP END DO
        endif
      enddo
    enddo

  end subroutine LawxMOSE


  !> What the channels handed the gas over MOSE's block, summed over the cells [per s]: the species' mass, momentum,
  !  energy, datum part. On a cut-overlap mesh each cell with the volume it stands for (cutVol).
  subroutine Laws_Handed ( MOSE_domain, mass, mom, energy, datum )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: nsc, nu, np
    use hydraMI2_Mod_Coupling, only: cutOn, cutVol
    implicit none
    type(MOSE_domain_type), intent(in)  :: MOSE_domain
    real(R8),               intent(out) :: mass(nsc), mom(3), energy, datum
    integer :: n, b, s, i, j, k
    real(R8) :: vol

    mass = 0._R8; mom = 0._R8; energy = 0._R8; datum = 0._R8
    do n = 1, size(ch)
      do b = 1, size(MOSE_domain%blk)
        do k = 1, MOSE_domain%blk(b)%dim(3)
        do j = 1, MOSE_domain%blk(b)%dim(2)
        do i = 1, MOSE_domain%blk(b)%dim(1)
          if (cutOn) then
            vol = Part( ch(n), MEAN, b, i, j, k )*cutVol(b)%v(i,j,k)
          else
            vol = Part( ch(n), MEAN, b, i, j, k )*MOSE_domain%blk(b)%vol(i,j,k)
          endif
          do s = 1, nsc
            mass(s) = mass(s) + ch(n)%blk(b)%g(s,i,j,k)*vol
          enddo
          mom    = mom    + ch(n)%blk(b)%g(nu:nu+2,i,j,k)*vol
          energy = energy + ch(n)%blk(b)%g(np,i,j,k)*vol
          datum  = datum  + ch(n)%blk(b)%g(0,i,j,k)*vol
        enddo; enddo; enddo
      enddo
    enddo

  end subroutine Laws_Handed


  !> One report line per channel: the mass it moved over MOSE's block [kg/s], its books summed over the cells (on a
  !  cut-overlap mesh each with the volume it stands for, cutVol); one for what one end could not move with the other,
  !  when there is any; and, where IGLOO reports what it took or gave, the mass of its last sweep as IGLOO returned it
  !  (igloo: no volume taken).
  subroutine Report_Channels ( MOSE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: np
    use hydraMI2_Mod_Coupling, only: cutOn, cutVol
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    integer  :: n, b, d(3)
    real(R8) :: moved

    do n = 1, size(ch)
      moved = 0._R8
      do b = 1, size(MOSE_domain%blk)
        d = MOSE_domain%blk(b)%dim(1:3)
        if (cutOn) then
          if (ch(n)%gas > 0) then
            moved = moved + sum(ch(n)%blk(b)%g(np+1,:,:,:) &
                                *donor(ch(n)%gas)%blk(b)%g(MEAN + merge(0, KINDS, ch(n)%kept),:,:,:)*cutVol(b)%v)
          else
            moved = moved + sum(ch(n)%blk(b)%g(np+1,:,:,:)*cutVol(b)%v)
          endif
        elseif (ch(n)%gas > 0) then
          moved = moved + sum(ch(n)%blk(b)%g(np+1,:,:,:) &
                              *donor(ch(n)%gas)%blk(b)%g(MEAN + merge(0, KINDS, ch(n)%kept),:,:,:) &
                              *MOSE_domain%blk(b)%vol(1:d(1), 1:d(2), 1:d(3)))
        else
          moved = moved + sum(ch(n)%blk(b)%g(np+1,:,:,:)*MOSE_domain%blk(b)%vol(1:d(1), 1:d(2), 1:d(3)))
        endif
      enddo
      write(*,'(A,ES24.16)') ' [MI2-report] channel '//trim(ch(n)%name)//' moved [kg/s] ', moved
      if (ch(n)%short > 0._R8) &
        write(*,'(A,ES24.16)') ' [MI2-report] channel-short '//trim(ch(n)%name)//' [kg/s] ', ch(n)%short
      if (Lagged(ch(n))) &
        write(*,'(A,ES24.16)') ' [MI2-report] channel-igloo '//trim(ch(n)%name)//' [kg/s] ', ch(n)%igloo
    enddo

  end subroutine Report_Channels

end module hydraMI2_Law_Channels
