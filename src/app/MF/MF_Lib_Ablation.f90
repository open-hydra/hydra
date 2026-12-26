module hydraMF_Lib_Ablation
  !< hydra's half of the coupled ablating wall.
  !<
  !< A FUSS face of type 307 is paired with a MOSE 103 face as a 103 face is
  !< (is_coupled_FUSS), but nothing conducts across it. FUSS solves the surface energy
  !< balance of an ablating wall from exchange values, and the MOSE face blows the gas
  !< the solid emits (MOSE_Lib_BC_Fluxes_GSI_Coupled). One coupling step (time-accurate,
  !< so FUSS_iter = MOSE_iter = 1) is
  !<
  !<   Ablation_To_FUSS  MOSE at t*:       env_now = [p_w, rho_e u_e C_H, h_r, q_rad]
  !<   FUSS%solve        the surface balance gives T_w, the Darcy solve mdot_pg
  !<   Ablation_To_MOSE  FUSS at t* + dt:  MOSE bc%Tw = T_w, bc%mdot = mdot_pg
  !<   MOSE%solve        the face blows mdot_pg at T_w
  !<
  !< rho_e u_e C_H is the blown transfer coefficient read off MOSE's wall heat flux at T_w,
  !< q_w / (h_r - h_ew(T_w)): thesis eq. 3.51 evaluated on the CFD side, where the wall
  !< already blows, so FUSS runs the face at lambda = 0. h_r comes per face from
  !< [HYDRA-Ablation] wall-file (an adiabatic-wall MOSE run, made by
  !< tools/hr_producer.py); h_ew is the enthalpy of the edge gas at T_w from MOSE's tables,
  !< shifted by [HYDRA-Ablation] enthalpy-datum into the datum of h_r (that of FUSS's B'
  !< tables, whose h_w the surface balance subtracts from h_r). The edge gas is the face's
  !< own when its wall-file row carries the mass fractions (y_1 .. y_nsc after q_rad: the
  !< adiabatic run's boundary cell), else [HYDRA-Ablation] edge-gas. Where h_r - h_ew vanishes (the wall at
  !< the recovery temperature: 0/0) or q_w and h_r - h_ew disagree in sign, the face keeps
  !< the coefficient it used last (0 before the first).
  !<
  !< The interface energy: the gas leaves the solid with FUSS's h_g(p_w, T_w)
  !< (bc%edot_pg) and enters the gas with MOSE's enthalpy of the blown gas at T_w; the two
  !< differ by the tables' composition and datum. The blown gas is [MOSE-Coupled-Wall]
  !< pyrolysis-gas, or with pyrolysis-gas-file its composition at the partner's T_w (MOSE's
  !< Pyrolysis_Gas: every evaluation here takes it at the T_w MOSE blows at). Setup
  !< prints the largest difference over the temperatures both tables cover ([HYDRA-Ablation]
  !< energy-mismatch-max refuses above a bound) and refuses a pyrolysis-gas-file that does not
  !< cover them; every report line prints the energy both sides exchanged beside the mass.
  !<
  !< [HYDRA-Ablation] env-dump keeps the values handed FUSS at every FUSS
  !< step: Ablation_To_FUSS stages them, Ablation_Dump_Step adds the row after FUSS%solve (FUSS's
  !< clock after the step), Ablation_Write_Dump writes the file whole, a [FUSS-Ablation]
  !< coupled-env-file that a standalone FUSS run replays.
  !<
  !< Two remedies for the loose coupling (both keys read at setup):
  !< [HYDRA-Ablation] wall-pressure-file hands FUSS, whose Darcy solve opens the face at p_w, a p_w
  !< per face fixed in time (the adiabatic reference's, tools/hr_producer.py produce --pw-file)
  !< instead of MOSE's, which the plate's breathing feeds back into;
  !< [HYDRA-Ablation] coefficient-relaxation under-relaxes the coefficient against the lag of the
  !< loose coupling, C = C_last + omega (C_MOSE - C_last) from the second coupling step on.
  !< C_last is in no restart file: a restart's first coupling step is raw.
  !<
  !< Under MPI each half runs on the rank that holds its block: the MOSE
  !< partner's wall state (T_w, q_w, p_w) where the partner's block is, the exchange values
  !< where the face's FUSS block is, and T_w and mdot_pg back the same way
  !< (exchange_ablation_M2F/_F2M, on the pairing of the 103 exchange). Every rank reads the
  !< wall-file and the wall-pressure-file. The report's sums and the env-dump's rows are
  !< gathered on root and taken in FUSS bc order, so neither depends on the rank count.

  use iso_fortran_env, only: I4 => int32, R8 => real64
  implicit none
  private
  public :: Setup_Ablation_Coupling, Ablation_To_FUSS, Ablation_To_MOSE, Report_Ablation_Coupling
  public :: Ablation_Dump_Step, Ablation_Stages_Begin, Ablation_Dump_Stages, Ablation_Write_Dump, Ablation_Handover
  public :: Handed_Wall
  public :: n_ablating
  public :: Ablation_Stage_Iterations, Ablation_Iterate_Begin, Ablation_Iterate_Trial, Ablation_Iterate_Test, &
            Ablation_Iterate_End

  integer, save :: n_ablating = 0                            !< number of FUSS 307 faces
  real(R8), allocatable, save :: hr_face(:), qrad_face(:)    !< per FUSS bc index, from wall-file
  real(R8), allocatable, save :: C_now(:), C_last(:)         !< rho_e u_e C_H of this and of the last step
  real(R8), allocatable, save :: C_raw(:)                    !< rho_e u_e C_H of MOSE's state, before the relaxation
  real(R8), allocatable, save :: Tw_last(:)                  !< T_w of the last step
  real(R8), allocatable, save :: y_face(:,:)                 !< h_ew's mass fractions (MOSE species, FUSS bc index)
  integer, save :: n_hold = 0                                !< faces that kept their coefficient this step
  real(R8), allocatable, save :: ws_face(:,:)                !< (NAB_M2F, FUSS bc index): T_w, q_w, p_w of the MOSE partner
  real(R8), allocatable, save :: ef_face(:,:)                !< (NAB_F2M, FUSS bc index): T_w, mdot_pg handed the partner

  ! [HYDRA-Ablation] wall-pressure-file and coefficient-relaxation, fixed at setup
  real(R8), allocatable, save :: pw_face(:)                  !< p_w handed FUSS, per FUSS bc index; unallocated = MOSE's
  real(R8), save :: omega = 1d0                              !< C = C_last + omega (C_MOSE - C_last); 1 = MOSE's C as it is
  logical,  save :: C_last_set = .false.                     !< C_last holds a coupling step's C (false before the first)
  logical,  save :: relax_noted = .false.                    !< the warning of omega < 1 printed (Ablation_To_FUSS)
  integer,  save :: n_iter_max = 0                           !< [HYDRA-Ablation] stage-iterations: retries per stage at most

  ! [HYDRA-Ablation] stage-iterations: the exchange iterated within a stage, per FUSS bc index of a
  ! 307 face, where the face's FUSS block is: the trial T_w handed MOSE (it_x) and f = T_F - it_x, T_F FUSS's wall
  ! temperature for the coefficient taken at it_x; the trial before (it_xp, it_fp); the bracket of the root (it_lo, it_hi);
  ! the retries (it_n); converged (it_done); the last retry did not halve |f| (it_stall)
  integer, save :: n_hold_call = 0                           !< the holds of the last Ablation_To_FUSS (a retry replaces them)
  real(R8), allocatable, save :: it_x(:), it_f(:), it_xp(:), it_fp(:), it_lo(:), it_hi(:)
  integer,  allocatable, save :: it_n(:)
  logical,  allocatable, save :: it_done(:), it_stall(:)
  real(R8), save :: it_sum = 0d0, it_cnt = 0d0, it_maxr = 0d0 !< this step: retries summed, face-stages, the most retries
  real(R8), save :: it_capped = 0d0, it_res = 0d0            !< this step: face-stages at the cap, the largest |f|/T_w
  real(R8), save :: it_mneg = 0d0                            !< this step: the largest -m of the faces that retried
  logical,  save :: it_warned = .false.                      !< the cap's warning printed (once per run)

  ! [HYDRA-Ablation] env-dump; dump_file unallocated = no dump
  character(len=:), allocatable, save :: dump_file           !< OUTPUT/<env-dump>, fixed at setup
  integer,  allocatable, save :: dump_key(:,:)               !< b i j k f of each 307 face, FUSS bc order
  integer,  allocatable, save :: dump_bc(:)                  !< its FUSS bc index
  real(R8), allocatable, save :: env_step(:,:)               !< env_now (1:4, face) of the step under way
  real(R8), allocatable, save :: dump_t(:)                   !< FUSS's clock of each row (row 1: its setup)
  real(R8), allocatable, save :: dump_env(:,:,:)             !< env_now (1:4, face, row)
  integer, save :: n_rows = 0                                !< rows held: FUSS steps + 1
  ! env-dump on the stage-by-stage path: env_now before FUSS's Begin (stage 0) and of every stage (the last
  ! exchange made for it: a stage evaluated again keeps its last values), (1:4, face, 0:stage) of the step under
  ! way, then of every step with its dt; written as "// stages" blocks by Ablation_Write_Dump
  real(R8), allocatable, save :: stg_env(:,:,:)              !< (4, face, 0:stage) of the step under way (root's is kept)
  !> What a stage of stg_env holds until its exchange writes it (Ablation_Stages_Begin, at every step): a p_w the
  !> replay of the dump refuses (FUSS test/unit/shared_step_check: every row has p_w > 0)
  real(R8), parameter :: STG_UNSET = -1d0
  real(R8), allocatable, save :: stg_rows(:,:,:,:)           !< (4, face, 0:stage, step)
  real(R8), allocatable, save :: stg_dt(:)                   !< FUSS's dtglobal of each step
  integer, save :: n_stg = 0, n_stg_rk = 0                   !< steps held, stages per step
  ! [HYDRA-Ablation] handover-dump; ho_file unallocated = no file. Root writes it as it goes, from its first row
  character(len=:), allocatable, save :: ho_file             !< OUTPUT/<handover-dump>, fixed at setup
  integer, save :: ho_unit = 0                               !< its unit on root (a NEWUNIT value: negative)
  logical, save :: ho_open = .false.                         !< root has opened it
  integer, save :: ho_step(2) = 0                            !< the steps side F and side G have written

  !> The coefficient is held when |h_r - h_ew| < HOLD_REL * max(|h_r|, |h_ew|).
  real(R8), parameter :: HOLD_REL = 1.0d-3

contains

  subroutine Setup_Ablation_Coupling ( FUSS_domain, MOSE_domain, level, stages )
    !< Once, after the coupling schedule: refuse what cannot run, read the per-face h_r and
    !< q_rad, and make the MOSE partners of the 307 faces blow.
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use FUSS_Config_Types_m,   only: FUSS_obj_ablation => obj_ablation, FUSS_obj_time_scheme => obj_time_scheme
    use MOSE_Config_Types_m,   only: MOSE_obj_coupled_wall => obj_coupled_wall
    use MOSE_Global_m,         only: nsc
    use MOSE_Lib_BC_Fluxes_GSI_Coupled, only: Pyrolysis_Gas_Is_Set
    use hydra_Config_Types_m,  only: hydra_obj_io, hydra_obj_ablation
    use hydraMF_Mod_CouplingExchange, only: partner_of_FUSS_bc, NAB_M2F, NAB_F2M
    use FUSS_Mod_MPI,          only: mpi_is_root, FUSS_is_local_block => is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: FUSS_domain
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
    integer, intent(in) :: level
    logical, intent(in), optional :: stages  !< MOSE and FUSS advance stage by stage (hydraMF_Mod_Stages)
    ! Local
    integer :: i, j, k, nb, u, ios, b, ii, jj, kk, f, ntok, ncol
    real(R8) :: hr, qr, dh_max
    real(R8), allocatable :: y(:)
    character(len=1024) :: line, fname
    logical, allocatable :: seen(:)

    ! [HYDRA-Ablation] coefficient-relaxation, read from its text: a value that is not one number in (0, 1] is
    ! refused (the registry keeps a real key's default when FiNeR cannot read its value)
    line = adjustl(hydra_obj_ablation % coefficient_relaxation)
    ios  = 1
    if ( Count_Values ( line ) == 1 ) read ( line, *, iostat=ios ) omega
    if ( ios /= 0 .or. .not. ( omega > 0d0 .and. omega <= 1d0 ) ) &
      call Stop_Ablation ( '[HYDRA-Ablation] coefficient-relaxation must be one number > 0 and <= 1 (1: MOSE''s '// &
                           'coefficient as it is), not "'//trim(line)//'"' )

    ! [HYDRA-Ablation] stage-iterations, read from its text: digits only (a sign, a point, a word,
    ! nothing: refused, on every compiler's list-directed read alike)
    line = adjustl(hydra_obj_ablation % stage_iterations)
    ios  = 1
    if ( len_trim(line) > 0 .and. verify ( trim(line), '0123456789' ) == 0 ) read ( line, *, iostat=ios ) n_iter_max
    if ( ios /= 0 ) &
      call Stop_Ablation ( '[HYDRA-Ablation] stage-iterations must be one integer >= 0 (0: one exchange per stage), '// &
                           'not "'//trim(line)//'"' )

    n_ablating = 0
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type == 307 ) n_ablating = n_ablating + 1
    enddo
    if ( n_ablating == 0 ) then
      if ( trim(hydra_obj_ablation % env_dump) /= 'none' ) &
        call Stop_Ablation ( '[HYDRA-Ablation] env-dump is set, but FUSS''s bc.txt has no coupled ablating wall (307)' )
      if ( trim(hydra_obj_ablation % wall_pressure_file) /= 'none' ) &
        call Stop_Ablation ( '[HYDRA-Ablation] wall-pressure-file is set, but FUSS''s bc.txt has no coupled ablating '// &
                             'wall (307)' )
      if ( omega /= 1d0 ) &
        call Stop_Ablation ( '[HYDRA-Ablation] coefficient-relaxation is not 1, but FUSS''s bc.txt has no coupled '// &
                             'ablating wall (307)' )
      if ( trim(hydra_obj_ablation % handover_dump) /= 'none' ) &
        call Stop_Ablation ( '[HYDRA-Ablation] handover-dump is set, but FUSS''s bc.txt has no coupled ablating '// &
                             'wall (307)' )
      ! 30: the key's default (Register_Ablation.f90); the value was read above, so this one is a valid count
      if ( n_iter_max /= 30 ) &
        call Stop_Ablation ( '[HYDRA-Ablation] stage-iterations is not its default (30), but FUSS''s bc.txt has no '// &
                             'coupled ablating wall (307)' )
      return
    endif

    if ( .not. hydra_obj_io % coupling_wall ) &
      call Stop_Ablation ( 'a coupled ablating wall (FUSS 307) needs [HYDRA-IO] coupling-wall = true: '// &
                           'its values are exchanged in the coupling calls' )
    ! No under-relaxation in a time-accurate coupling, stage by stage or not (Check_Relaxation); accepted when the
    ! coupling is not time-accurate: MOSE steady in pseudo-time between the exchanges, the relaxation steadies the
    ! exchange. hydra_obj_sim_param%time_accurate is read by Read_Inifile before this setup runs; Ablation_To_FUSS
    ! runs the same check before every exchange
    call Check_Relaxation ( stages, .false. )
    if ( trim(FUSS_obj_ablation % coupled_env_file) /= 'none' ) &
      call Stop_Ablation ( '[FUSS-Ablation] coupled-env-file is a standalone test key: under hydra the exchange '// &
                           'fills the values of the 307 faces' )
    if ( .not. allocated ( MOSE_obj_coupled_wall % pyrolysis_gas_T ) .and. &
         .not. Pyrolysis_Gas_Is_Set ( MOSE_obj_coupled_wall % pyrolysis_gas ) ) &
      call Stop_Ablation ( '[MOSE-Coupled-Wall] pyrolysis-gas is required: the mass fractions of the gas the MOSE '// &
                           'partners of the 307 faces blow, one per species in phase.txt order, summing to 1 (or '// &
                           'pyrolysis-gas-file: such compositions against the wall temperature)' )

    ! h_r and q_rad, one row per 307 face; with nsc more values, the face's edge gas
    nb = FUSS_domain % nbound
    allocate ( hr_face(nb), qrad_face(nb), C_now(nb), C_last(nb), C_raw(nb), Tw_last(nb), seen(nb), y_face(nsc,nb), &
               y(nsc) )
    hr_face = 0d0 ; qrad_face = 0d0 ; C_now = 0d0 ; C_last = 0d0 ; C_raw = 0d0 ; Tw_last = 0d0 ; seen = .false.
    y_face = 0d0
    ncol = 0
    if ( trim(hydra_obj_ablation % wall_file) == 'none' ) &
      call Stop_Ablation ( '[HYDRA-Ablation] wall-file is required with a 307 face (h_r and q_rad of every face)' )
    fname = 'INPUT/'//trim(hydra_obj_ablation % wall_file)
    open ( newunit=u, file=trim(fname), status='old', action='read', iostat=ios )
    if ( ios /= 0 ) call Stop_Ablation ( 'cannot open '//trim(fname)//' ([HYDRA-Ablation] wall-file)' )
    do
      read ( u, '(A)', iostat=ios ) line
      if ( ios /= 0 ) exit
      line = adjustl(line)
      if ( len_trim(line) == 0 ) cycle
      if ( line(1:1) == '#' .or. line(1:2) == '//' ) cycle
      ntok = Count_Values ( line )
      if ( ntok /= 7 .and. ntok /= 7 + nsc ) &
        call Stop_Ablation ( trim(fname)//': a row is not "b i j k f h_r q_rad" or "b i j k f h_r q_rad y_1 .. y_nsc" '// &
                             '(one mass fraction per MOSE species): '//trim(line) )
      if ( ncol == 0 ) ncol = ntok
      if ( ntok /= ncol ) &
        call Stop_Ablation ( trim(fname)//': the mass fractions y_1 .. y_nsc are on every row or on none: '//trim(line) )
      if ( ntok == 7 ) then
        read ( line, *, iostat=ios ) b, ii, jj, kk, f, hr, qr
      else
        read ( line, *, iostat=ios ) b, ii, jj, kk, f, hr, qr, y
      endif
      if ( ios /= 0 ) call Stop_Ablation ( trim(fname)//': a row is not "b i j k f h_r q_rad [y_1 .. y_nsc]": '// &
                                           trim(line) )
      k = 0
      do i = 1, nb
        if ( FUSS_domain % bc(i) % type /= 307 ) cycle
        if ( FUSS_domain % bc(i) % b == b  .and. FUSS_domain % bc(i) % i == ii .and. &
             FUSS_domain % bc(i) % j == jj .and. FUSS_domain % bc(i) % k == kk .and. &
             FUSS_domain % bc(i) % f == f ) then
          k = i
          exit
        endif
      enddo
      if ( k == 0 ) call Stop_Ablation ( trim(fname)//': a row names no 307 face of FUSS''s bc.txt: '//trim(line) )
      if ( seen(k) ) call Stop_Ablation ( trim(fname)//': a 307 face has two rows: '//trim(line) )
      if ( .not. ( abs(hr) <= huge(hr) ) ) call Stop_Ablation ( trim(fname)//': h_r must be finite: '//trim(line) )
      if ( .not. ( qr >= 0d0 ) ) call Stop_Ablation ( trim(fname)//': q_rad must be >= 0: '//trim(line) )
      if ( ntok > 7 ) then
        if ( .not. all ( y >= 0d0 ) .or. .not. ( abs ( sum(y) - 1d0 ) <= 1d-10 ) ) &
          call Stop_Ablation ( trim(fname)//': the mass fractions of a row must be >= 0 and sum to 1: '//trim(line) )
        y_face(:,k) = y
      endif
      seen(k) = .true. ; hr_face(k) = hr ; qrad_face(k) = qr
    enddo
    close ( u )
    do i = 1, nb
      if ( FUSS_domain % bc(i) % type == 307 .and. .not. seen(i) ) then
        write ( line, '(A,5(1X,I0))' ) 'no row for the 307 face (b i j k f)', FUSS_domain % bc(i) % b, &
          FUSS_domain % bc(i) % i, FUSS_domain % bc(i) % j, FUSS_domain % bc(i) % k, FUSS_domain % bc(i) % f
        call Stop_Ablation ( trim(fname)//': '//trim(line) )
      endif
    enddo

    ! The edge gas, whose enthalpy at T_w is h_ew: the rows' own, or [HYDRA-Ablation] edge-gas for every face
    if ( ncol > 7 ) then
      if ( trim(hydra_obj_ablation % edge_gas) /= 'none' ) &
        call Stop_Ablation ( trim(fname)//' gives every face its edge gas (the y columns): [HYDRA-Ablation] edge-gas '// &
                             'must not be set as well' )
    else
      if ( trim(hydra_obj_ablation % edge_gas) == 'none' ) then
        if ( nsc /= 1 ) call Stop_Ablation ( '[HYDRA-Ablation] edge-gas is required with more than one MOSE species '// &
                                             '(or the y columns in '//trim(fname)//')' )
        y = 1d0
      else
        read ( hydra_obj_ablation % edge_gas, *, iostat=ios ) y
        if ( ios /= 0 ) call Stop_Ablation ( '[HYDRA-Ablation] edge-gas: one mass fraction per MOSE species, '// &
                                             'blank-separated, cannot be read from "'// &
                                             trim(hydra_obj_ablation % edge_gas)//'"' )
        if ( .not. all ( y >= 0d0 ) .or. .not. ( abs ( sum(y) - 1d0 ) <= 1d-10 ) ) &
          call Stop_Ablation ( '[HYDRA-Ablation] edge-gas: the mass fractions must be >= 0 and sum to 1' )
      endif
      do i = 1, nb
        if ( FUSS_domain % bc(i) % type == 307 ) y_face(:,i) = y
      enddo
    endif

    ! The wall pressure handed FUSS: [HYDRA-Ablation] wall-pressure-file's, or MOSE's (pw_face unallocated)
    if ( trim(hydra_obj_ablation % wall_pressure_file) /= 'none' ) call Read_Wall_Pressure_File ( FUSS_domain )

    ! The enthalpy the pyrolysis gas leaves the solid with against the one MOSE blows it in with
    dh_max = -1d0
    if ( trim(hydra_obj_ablation % energy_mismatch_max) /= 'none' ) then
      read ( hydra_obj_ablation % energy_mismatch_max, *, iostat=ios ) dh_max
      if ( ios /= 0 .or. .not. ( dh_max >= 0d0 ) ) &
        call Stop_Ablation ( '[HYDRA-Ablation] energy-mismatch-max: a value >= 0 in J/kg, or none: "'// &
                             trim(hydra_obj_ablation % energy_mismatch_max)//'"' )
    endif
    call Check_Interface_Energy ( FUSS_domain, dh_max )

    ! The partners blow. Until FUSS has a wall temperature they hold the solid's boundary
    ! cell temperature (as the surface balance's first Newton start does), and nothing:
    ! the temperature from the rank that holds the face's FUSS block (Hand_To_Partners).
    allocate ( ws_face(NAB_M2F,nb), ef_face(NAB_F2M,nb) )
    ws_face = 0d0 ; ef_face = 0d0
    allocate ( it_x(nb), it_f(nb), it_xp(nb), it_fp(nb), it_lo(nb), it_hi(nb), it_n(nb), it_done(nb), it_stall(nb) )
    it_x = 0d0 ; it_f = 0d0 ; it_xp = 0d0 ; it_fp = 0d0 ; it_lo = 0d0 ; it_hi = 0d0 ; it_n = 0
    it_done = .true. ; it_stall = .false.
    do i = 1, nb
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      j = partner_of_FUSS_bc ( level, i )
      if ( j <= 0 ) call Stop_Ablation ( 'a 307 face has no MOSE 103 partner: its connectivity record must name '// &
                                         'the MOSE 103 face it is coupled to' )
      MOSE_domain % bc(j) % blowing    = .true.
      MOSE_domain % bc(j) % mdot       = 0d0
      MOSE_domain % bc(j) % mdot_blown = 0d0
      if ( FUSS_is_local_block ( FUSS_domain % bc(i) % b ) ) &
        ef_face(:,i) = [ FUSS_domain % blk(FUSS_domain % bc(i) % b) % T(FUSS_domain % bc(i) % i, &
                           FUSS_domain % bc(i) % j, FUSS_domain % bc(i) % k), 0d0 ]
    enddo
    call Hand_To_Partners ( FUSS_domain, MOSE_domain, level )

    ! env-dump: the faces in FUSS bc order and the first row, FUSS's start time (0, or a restart's
    ! SOLUTIONTIME) without values: FUSS's setup ran before this, so its faces kept p-wall
    if ( trim(hydra_obj_ablation % env_dump) /= 'none' ) then
      if ( .not. FUSS_obj_time_scheme % time_accurate ) &
        call Stop_Ablation ( '[HYDRA-Ablation] env-dump needs [FUSS-Numerics] time-accurate = true: its rows carry '// &
                             'FUSS''s clock, which a standalone replay runs from the same start time' )
      dump_file = 'OUTPUT/'//trim(hydra_obj_ablation % env_dump)
      allocate ( dump_key(5,n_ablating), dump_bc(n_ablating), env_step(4,n_ablating), dump_t(64), &
                 dump_env(4,n_ablating,64) )
      k = 0
      do i = 1, nb
        if ( FUSS_domain % bc(i) % type /= 307 ) cycle
        k = k + 1
        dump_bc(k)    = i
        dump_key(:,k) = [ FUSS_domain % bc(i) % b, FUSS_domain % bc(i) % i, FUSS_domain % bc(i) % j, &
                          FUSS_domain % bc(i) % k, FUSS_domain % bc(i) % f ]
      enddo
      env_step = 0d0
      n_rows = 1
      dump_t(1) = FUSS_domain % time
      dump_env(:,:,1) = 0d0
      allocate ( stg_env(4,n_ablating,0:3) )
      stg_env = STG_UNSET
    endif
    ! handover-dump: root opens the file at its first row (Ablation_Handover), on the stage-by-stage path only
    if ( trim(hydra_obj_ablation % handover_dump) /= 'none' ) &
      ho_file = 'OUTPUT/'//trim(hydra_obj_ablation % handover_dump)

    if ( mpi_is_root ) then
      write (*,'(A,I0,A)') ' [hydra] coupled ablating wall: ', n_ablating, ' FUSS 307 faces; their MOSE 103 partners blow'
      write (*,'(A,2ES13.5,A,2ES12.4)') '         h_r [J/kg]', minval(hr_face, mask=seen), maxval(hr_face, mask=seen), &
                                        '   q_rad [W/m2]', minval(qrad_face, mask=seen), maxval(qrad_face, mask=seen)
      write (*,'(A,ES13.5,A,ES9.2,A)') '         enthalpy-datum [J/kg]', hydra_obj_ablation % enthalpy_datum, &
                                       '   coefficient held below |h_r - h_ew| =', HOLD_REL, ' of the larger'
      if ( ncol > 7 ) then
        write (*,'(A)') '         edge gas of h_ew: per face (the y columns of '//trim(fname)//')'
      else
        write (*,'(A)') '         edge gas of h_ew: [HYDRA-Ablation] edge-gas, every face'
      endif
      if ( allocated(dump_file) ) write (*,'(A)') '         the exchange values of every FUSS step: '//dump_file// &
                                                   ' ([HYDRA-Ablation] env-dump)'
      if ( allocated(ho_file) ) write (*,'(A)') '         the wall values handed over at every stage: '//ho_file// &
                                                 ' ([HYDRA-Ablation] handover-dump, stage by stage only)'
      if ( allocated(pw_face) ) write (*,'(A,2ES14.6,A)') '         p_w handed FUSS [Pa]', &
        minval(pw_face, mask=pw_face > 0d0), maxval(pw_face), ', fixed in time: INPUT/'// &
        trim(hydra_obj_ablation % wall_pressure_file)//' ([HYDRA-Ablation] wall-pressure-file), not MOSE''s'
      if ( omega < 1d0 ) write (*,'(A,F8.5,A)') '         rho_e u_e C_H under-relaxed: C_last + omega (C_MOSE - C_last), '// &
        'omega =', omega, ', from the second coupling step on ([HYDRA-Ablation] coefficient-relaxation)'
      if ( allocated ( MOSE_obj_coupled_wall % pyrolysis_gas_T ) ) then
        associate ( Tr => MOSE_obj_coupled_wall % pyrolysis_gas_T )
          write (*,'(A,I0,A,2F10.3,A)') '         blown gas: its composition at the partner''s T_w, ', size(Tr), &
            ' rows over T [K]', Tr(1), Tr(size(Tr)), ' ([MOSE-Coupled-Wall] pyrolysis-gas-file '// &
            trim(MOSE_obj_coupled_wall % pyrolysis_gas_file)//')'
        end associate
      endif
    endif

  end subroutine Setup_Ablation_Coupling


  subroutine Read_Wall_Pressure_File ( FUSS_domain )
    !< Setup, [HYDRA-Ablation] wall-pressure-file: INPUT/<file>, one row "b i j k f p_w" per 307 face
    !< (FUSS's bc.txt indices; // or # comment lines), the p_w [Pa] Ablation_To_FUSS hands that face
    !< at every step instead of MOSE's.
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use hydra_Config_Types_m,  only: hydra_obj_ablation
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    ! Local
    integer  :: i, k, u, ios, b, ii, jj, kk, f
    real(R8) :: pw
    character(len=1024) :: line, fname
    character(len=128)  :: msg
    logical, allocatable :: seen(:)

    fname = 'INPUT/'//trim(hydra_obj_ablation % wall_pressure_file)
    allocate ( pw_face(FUSS_domain % nbound), seen(FUSS_domain % nbound) )
    pw_face = 0d0 ; seen = .false.
    open ( newunit=u, file=trim(fname), status='old', action='read', iostat=ios )
    if ( ios /= 0 ) call Stop_Ablation ( 'cannot open '//trim(fname)//' ([HYDRA-Ablation] wall-pressure-file)' )
    do
      read ( u, '(A)', iostat=ios ) line
      if ( ios /= 0 ) exit
      line = adjustl(line)
      if ( len_trim(line) == 0 ) cycle
      if ( line(1:1) == '#' .or. line(1:2) == '//' ) cycle
      ios = 1
      if ( Count_Values ( line ) == 6 ) read ( line, *, iostat=ios ) b, ii, jj, kk, f, pw
      if ( ios /= 0 ) call Stop_Ablation ( trim(fname)//': a row is not "b i j k f p_w": '//trim(line) )
      k = 0
      do i = 1, FUSS_domain % nbound
        if ( FUSS_domain % bc(i) % b == b  .and. FUSS_domain % bc(i) % i == ii .and. &
             FUSS_domain % bc(i) % j == jj .and. FUSS_domain % bc(i) % k == kk .and. &
             FUSS_domain % bc(i) % f == f ) then
          k = i
          exit
        endif
      enddo
      if ( k == 0 ) call Stop_Ablation ( trim(fname)//': a row names no face of FUSS''s bc.txt: '//trim(line) )
      if ( FUSS_domain % bc(k) % type /= 307 ) then
        write ( msg, '(A,I0,A)' ) ': a row names a FUSS face of type ', FUSS_domain % bc(k) % type, &
                                  ', not a coupled ablating wall (307):'
        call Stop_Ablation ( trim(fname)//trim(msg)//' '//trim(line) )
      endif
      if ( seen(k) ) call Stop_Ablation ( trim(fname)//': a 307 face has two rows: '//trim(line) )
      if ( .not. ( pw > 0d0 .and. pw <= huge(pw) ) ) &
        call Stop_Ablation ( trim(fname)//': p_w must be finite and > 0: '//trim(line) )
      seen(k) = .true. ; pw_face(k) = pw
    enddo
    close ( u )
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type == 307 .and. .not. seen(i) ) then
        write ( line, '(A,5(1X,I0))' ) 'no row for the 307 face (b i j k f)', FUSS_domain % bc(i) % b, &
          FUSS_domain % bc(i) % i, FUSS_domain % bc(i) % j, FUSS_domain % bc(i) % k, FUSS_domain % bc(i) % f
        call Stop_Ablation ( trim(fname)//': '//trim(line) )
      endif
    enddo

  end subroutine Read_Wall_Pressure_File


  subroutine Ablation_To_FUSS ( FUSS_domain, MOSE_domain, level, stage, retry )
    !< Before FUSS%solve: the exchange values of every 307 face from the MOSE state at t*.
    !< The partner's wall state is taken where the partner's block is, the values where the
    !< face's FUSS block is (exchange_ablation_M2F in between). On the stage-by-stage path
    !< (hydraMF_Mod_Stages) it runs before FUSS's Begin (stage = 1) and before each stage
    !< from the second on (stage = k): the count of held faces adds up the stages of the
    !< step, and env-dump keeps the values before Begin and those of every stage (Ablation_Dump_Stages).
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Lib_BC_Fluxes_GSI_Coupled, only: Coupled_Wall_State, Mixture_Enthalpy, Pyrolysis_Gas
    use hydra_Config_Types_m,  only: hydra_obj_ablation
    use hydraMF_Mod_CouplingExchange, only: partner_of_FUSS_bc, exchange_ablation_M2F
    use FUSS_Mod_MPI,          only: FUSS_is_local_block => is_local_block, mpi_reduce_sum_r8_array, mpi_is_root
    use MOSE_Mod_MPI,          only: MOSE_is_local_block => is_local_block
    use MOSE_Config_Types_m,   only: MOSE_obj_time_scheme => obj_time_scheme
    implicit none
    type(FUSS_domain_type), intent(inout) :: FUSS_domain
    type(MOSE_domain_type), intent(in)    :: MOSE_domain
    integer, intent(in) :: level
    integer, intent(in), optional :: stage  !< the stage it is for, on the stage-by-stage path (absent: per-solver)
    logical, intent(in), optional :: retry  !< a retry of the stage (stage-iterations): its holds replace the last call's
    ! Local
    integer  :: i, j, k, Bm, n_hold0
    real(R8) :: T_w, q_w, p_w, h_ew, den, C
    logical  :: relax, retry_, note
    character(len=40) :: gas
    character(len=12) :: a

    if ( n_ablating == 0 ) return

    ! MOSE's half, at each partner this rank holds: the wall gas of the last MOSE step, the
    ! blown gas if the face blew, else the cell's
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      j   = partner_of_FUSS_bc ( level, i )
      Bm  = MOSE_domain % bc(j) % b
      if ( .not. MOSE_is_local_block ( Bm ) ) cycle
      T_w = MOSE_domain % bc(j) % Tw
      if ( MOSE_domain % bc(j) % mdot_blown > 0d0 ) then
        call Coupled_Wall_State ( MOSE_domain % bc(j) % i, MOSE_domain % bc(j) % j, MOSE_domain % bc(j) % k, &
                                  MOSE_domain % bc(j) % f, MOSE_domain % blk(Bm), T_w, q_w, p_w, &
                                  y_wall = Pyrolysis_Gas ( T_w ) )
      else
        call Coupled_Wall_State ( MOSE_domain % bc(j) % i, MOSE_domain % bc(j) % j, MOSE_domain % bc(j) % k, &
                                  MOSE_domain % bc(j) % f, MOSE_domain % blk(Bm), T_w, q_w, p_w )
      endif
      ws_face(:,i) = [ T_w, q_w, p_w ]
    enddo
    call exchange_ablation_M2F ( ws_face, level )

    ! FUSS's half, at each face this rank holds; on a retry of the stage, the holds of the call before are taken back
    retry_ = .false.
    if ( present(retry) ) retry_ = retry
    if ( retry_ ) then
      n_hold = n_hold - n_hold_call
    elseif ( .not. present(stage) ) then
      n_hold = 0
      it_cnt = 0d0   ! each solver takes its own stages: no stage is iterated, the report's line ends without the counts
    elseif ( stage == 1 ) then
      n_hold = 0
    endif
    n_hold0 = n_hold
    ! No relaxed coefficient in a time-accurate run, whoever set the flag (a reading of input.ini during the
    ! run): the setup's refusal, at the exchange it would act in (Check_Relaxation)
    call Check_Relaxation ( present(stage), .true. )
    ! omega < 1, accepted only in the loose coupling (Check_Relaxation), where FUSS advances in physical time on its own
    ! step: a 307 face needs [FUSS-Pyrolysis], which FUSS's setup refuses without [FUSS-Numerics] time-accurate. The
    ! coefficient then lags MOSE's while it changes, which a steady state does not see but a transient does. One line
    ! when that case begins to hold: omega and the solvers' own time-accurate keys are fixed at their setups, and
    ! hydra's time-accurate becoming true stops the run above, so once it holds it holds to the end
    note = omega < 1d0
    if ( note .and. .not. relax_noted .and. mpi_is_root ) then
      gas = '(MOSE steady between the exchanges)'
      if ( MOSE_obj_time_scheme % time_accurate ) gas = '(MOSE in physical time on its own step)'
      write (*,'(A,F7.5,A)') ' [WARNING] hydra 307: [HYDRA-Ablation] coefficient-relaxation = ', omega, ' while FUSS '// &
        'advances in physical time '//trim(gas)//': the coefficient FUSS is handed lags MOSE''s while it changes, so '// &
        'the wall history of the transient is not the physical one; a steady state is not affected'
    endif
    relax_noted = note
    relax  = omega < 1d0 .and. C_last_set
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      if ( .not. FUSS_is_local_block ( FUSS_domain % bc(i) % b ) ) cycle
      T_w  = ws_face(1,i)
      q_w  = ws_face(2,i)
      p_w  = ws_face(3,i)
      h_ew = Mixture_Enthalpy ( T_w, y_face(:,i) ) + hydra_obj_ablation % enthalpy_datum
      den  = hr_face(i) - h_ew
      C    = -1d0
      if ( abs(den) > HOLD_REL * max ( abs(hr_face(i)), abs(h_ew) ) ) C = q_w / den
      if ( .not. ( C >= 0d0 ) ) then
        C      = C_last(i)
        n_hold = n_hold + 1
        C_raw(i) = C
      else
        C_raw(i) = C
        ! [HYDRA-Ablation] coefficient-relaxation: omega of MOSE's change (C_last: the last coupling step's)
        if ( relax ) C = C_last(i) + omega * ( C - C_last(i) )
      endif
      C_now(i) = C
      if ( allocated(pw_face) ) p_w = pw_face(i)
      FUSS_domain % bca(FUSS_domain % bc(i) % aux) % env_now = [ p_w, C, hr_face(i), qrad_face(i) ]
    enddo
    n_hold_call = n_hold - n_hold0

    ! env-dump: the values of the step about to run (Ablation_Dump_Step adds its row after it),
    ! gathered on root, which writes the file. -0 where the rank does not hold the face: the
    ! sum over the ranks is then the holder's value bit for bit (x + -0 = x, +0 included).
    if ( allocated(dump_file) ) then
      env_step = -0d0
      do k = 1, n_ablating
        if ( FUSS_is_local_block ( FUSS_domain % bc(dump_bc(k)) % b ) ) &
          env_step(:,k) = FUSS_domain % bca(FUSS_domain % bc(dump_bc(k)) % aux) % env_now
      enddo
      call mpi_reduce_sum_r8_array ( env_step, 4*n_ablating )
      ! The file holds one form of rows (Ablation_Write_Dump). A run that changes its step while running (input.ini
      ! is read again as it runs) is refused here, before the first row of the other form; root holds the rows
      if ( present(stage) ) then
        if ( mpi_is_root .and. n_rows > 1 ) then
          write (a,'(I0)') n_rows - 1
          call Stop_Ablation ( '[HYDRA-Ablation] env-dump keeps one form of rows, and this run changed its step '// &
            'while running: '//trim(a)//' FUSS step(s) with each solver taking its own stages, now stage by stage '// &
            '([HYDRA-Parameters] time-accurate read again from input.ini). Keep one for the whole run, or run '// &
            'without env-dump' )
        endif
        stg_env(:,:,stage) = env_step
        ! what FUSS's Begin takes (all four values; a new type-2 run's first step runs a provisional pass of its
        ! stages with them): the exchange made for stage 1 before any retry of it
        if ( stage == 1 .and. .not. retry_ ) stg_env(:,:,0) = env_step
      elseif ( mpi_is_root .and. n_stg > 0 ) then
        write (a,'(I0)') n_stg
        call Stop_Ablation ( '[HYDRA-Ablation] env-dump keeps one form of rows, and this run changed its step '// &
          'while running: '//trim(a)//' step(s) stage by stage, now each solver takes its own stages '// &
          '([HYDRA-Parameters] time-accurate read again from input.ini). Keep one for the whole run, or run '// &
          'without env-dump' )
      endif
    endif

  end subroutine Ablation_To_FUSS


  subroutine Ablation_Dump_Step ( FUSS_domain )
    !< After every FUSS%solve, for [HYDRA-Ablation] env-dump: a row of FUSS's clock after the step and
    !< the values Ablation_To_FUSS handed it before (FUSS takes them once per step, after advancing
    !< its clock: Ablation_Update_Env). The rows are kept here, on root (Ablation_To_FUSS gathers
    !< them there); Ablation_Write_Dump writes them.
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use FUSS_Mod_MPI, only: mpi_is_root
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    ! Local
    real(R8), allocatable :: t(:), v(:,:,:)

    if ( .not. allocated(dump_file) .or. .not. mpi_is_root ) return
    if ( n_rows == size(dump_t) ) then
      allocate ( t(2*n_rows), v(4,n_ablating,2*n_rows) )
      t(1:n_rows) = dump_t
      v(:,:,1:n_rows) = dump_env
      call move_alloc ( t, dump_t )
      call move_alloc ( v, dump_env )
    endif
    n_rows = n_rows + 1
    dump_t(n_rows) = FUSS_domain % time
    dump_env(:,:,n_rows) = env_step

  end subroutine Ablation_Dump_Step


  subroutine Ablation_Stages_Begin ()
    !< Where every stage-by-stage step begins (hydraMF_Mod_Stages), for [HYDRA-Ablation] env-dump: every stage of
    !< stg_env (0, before Begin, among them) set to STG_UNSET, which the exchange of each stage overwrites
    !< (Ablation_To_FUSS). A stage whose exchange was not made reaches the dump with p_w = -1, which its replay
    !< refuses, instead of the values of the step before or of memory never written.
    implicit none

    if ( allocated(stg_env) ) stg_env = STG_UNSET

  end subroutine Ablation_Stages_Begin


  subroutine Ablation_Dump_Stages ( FUSS_domain, nrk )
    !< After every stage-by-stage step (hydraMF_Mod_Stages, after FUSS's End), for [HYDRA-Ablation]
    !< env-dump: the values Ablation_To_FUSS handed FUSS before its Begin (stage 0) and at each of the nrk
    !< stages (the last of a stage evaluated again) and FUSS's dtglobal, kept on root; Ablation_Write_Dump
    !< writes them as the stage-by-stage form that FUSS's test/unit/shared_step_check replays.
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use FUSS_Mod_MPI, only: mpi_is_root
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    integer, intent(in) :: nrk
    ! Local
    real(R8), allocatable :: d(:), v(:,:,:,:)

    if ( .not. allocated(dump_file) .or. .not. mpi_is_root ) return
    if ( .not. allocated(stg_rows) ) then
      allocate ( stg_rows(4, n_ablating, 0:nrk, 64), stg_dt(64) )
      n_stg_rk = nrk
    endif
    if ( n_stg == size(stg_dt) ) then
      allocate ( d(2*n_stg), v(4, n_ablating, 0:nrk, 2*n_stg) )
      d(1:n_stg) = stg_dt
      v(:,:,:,1:n_stg) = stg_rows
      call move_alloc ( d, stg_dt )
      call move_alloc ( v, stg_rows )
    endif
    n_stg = n_stg + 1
    stg_dt(n_stg) = FUSS_domain % dtglobal
    stg_rows(:,:,:,n_stg) = stg_env(:,:,0:nrk)

  end subroutine Ablation_Dump_Stages


  subroutine Ablation_Write_Dump ()
    !< [HYDRA-Ablation] env-dump, at every coupling output and at the end of the run: the rows so far,
    !< the file rewritten whole. Per 307 face, in FUSS bc order, a line "// face b i j k f" (FUSS's
    !< bc.txt indices) and its rows "t p_w rhoeUeCH h_r q_rad" with 17 significant digits, which a
    !< list-directed read returns as the same doubles: the per-face blocks of a [FUSS-Ablation]
    !< coupled-env-file. Other "//" lines are comments there.
    use FUSS_Mod_MPI, only: mpi_is_root
    use hydra_Config_Types_m, only: hydra_obj_sim_param
    implicit none
    ! Local
    integer :: u, ios, k, r, s

    if ( .not. allocated(dump_file) .or. .not. mpi_is_root ) return
    open ( newunit=u, file=dump_file, status='replace', action='write', iostat=ios )
    if ( ios /= 0 ) call Stop_Ablation ( 'cannot write '//dump_file//' ([HYDRA-Ablation] env-dump)' )
    if ( n_stg > 0 ) then
      ! the stage-by-stage form: rows "n k dt p_w rhoeUeCH h_r q_rad" per face, 17 significant digits; k = 0 the
      ! values before FUSS's Begin, k = 1 .. the last of each stage
      write (u,'(A)') '// hydra-MF [HYDRA-Ablation] env-dump, stage by stage: the exchange values handed FUSS''s '// &
                      'coupled ablating walls (307) before every step (k = 0) and at every stage of it (k = 1 ..: '// &
                      'the last of a stage evaluated again), one block per face'
      write (u,'(A)') '// replay: FUSS test/unit/shared_step_check replay <this file>, in a copy of the solid deck'
      write (u,'(A,I0,A,I0)') '// stages ', n_stg_rk, ' steps ', n_stg
      write (u,'(A)') '// n k dt p_w rhoeUeCH h_r q_rad   (SI)'
      do k = 1, n_ablating
        write (u,'(A,5(1X,I0))') '// face', dump_key(:,k)
        do r = 1, n_stg
          do s = 0, n_stg_rk
            write (u,'(I0,1X,I0,5(1X,ES24.16E3))') r, s, stg_dt(r), stg_rows(:,k,s,r)
          enddo
        enddo
      enddo
      close ( u )
      return
    endif
    write (u,'(A)') '// hydra-MF [HYDRA-Ablation] env-dump: the exchange values handed FUSS''s coupled ablating walls '// &
                    '(307), one block per face'
    write (u,'(A,I0,A)') '// ', n_rows - 1, ' FUSS steps: a row at FUSS''s start time without values (its setup), '// &
                         'then a row per step at its clock after the step'
    if ( hydra_obj_sim_param % time_accurate ) then
      write (u,'(A)') '// no replay: hydra imposed its shared step on FUSS ([HYDRA-Parameters] time-accurate = true), '// &
                      'which a standalone FUSS does not take'
    else
      write (u,'(A,I0)') '// replay: FUSS alone on the solid deck, this file in INPUT/ as [FUSS-Ablation] coupled-env-file, '// &
                         '[FUSS-Numerics] time-accurate = true, [FUSS-Parameters] iter-threshold = ', n_rows - 1
    endif
    write (u,'(A)') '// t p_w rhoeUeCH h_r q_rad   (SI)'
    do k = 1, n_ablating
      write (u,'(A,5(1X,I0))') '// face', dump_key(:,k)
      do r = 1, n_rows
        write (u,'(ES24.16E3,4(1X,ES24.16E3))') dump_t(r), dump_env(:,k,r)
      enddo
    enddo
    close ( u )

  end subroutine Ablation_Write_Dump


  subroutine Ablation_To_MOSE ( FUSS_domain, MOSE_domain, level )
    !< Before MOSE%solve: each partner blows what its 307 face emits, at its wall temperature.
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use FUSS_Mod_MPI,          only: FUSS_is_local_block => is_local_block
    implicit none
    type(FUSS_domain_type), intent(in)    :: FUSS_domain
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
    integer, intent(in) :: level
    ! Local
    integer  :: i

    if ( n_ablating == 0 ) return
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      if ( .not. FUSS_is_local_block ( FUSS_domain % bc(i) % b ) ) cycle
      ef_face(:,i) = Handed_Wall ( FUSS_domain, i )
    enddo
    call Hand_To_Partners ( FUSS_domain, MOSE_domain, level )

  end subroutine Ablation_To_MOSE


  function Handed_Wall ( FUSS_domain, i ) result ( v )
    !< What 307 face i hands its MOSE partner (Ablation_To_MOSE), read where the face's FUSS block is: the wall
    !< temperature of FUSS's surface balance (the cell's before the face has one) and the mass flux the face's
    !< last stage gave: type 2's of the step (the pressure solve), type 1's the line integral of that stage, in the
    !< face's cell (bc%mdot_pg holds the stage before's, the copy its balance read)
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use FUSS_Config_Types_m,   only: FUSS_obj_darcy => obj_darcy
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    integer, intent(in) :: i
    real(R8) :: v(2)

    v(1) = FUSS_domain % bca(FUSS_domain % bc(i) % aux) % Tw_prev
    if ( .not. ( v(1) > 0d0 ) ) v(1) = FUSS_domain % blk(FUSS_domain % bc(i) % b) % T(FUSS_domain % bc(i) % i, &
                                         FUSS_domain % bc(i) % j, FUSS_domain % bc(i) % k)
    v(2) = FUSS_domain % bc(i) % mdot_pg
    if ( .not. FUSS_obj_darcy % enabled ) v(2) = FUSS_domain % blk(FUSS_domain % bc(i) % b) % mdot_pg( &
                                                   FUSS_domain % bc(i) % i, FUSS_domain % bc(i) % j, FUSS_domain % bc(i) % k)

  end function Handed_Wall


  subroutine Ablation_Handover ( side, FUSS_domain, MOSE_domain, level, k )
    !< [HYDRA-Ablation] handover-dump, at stage k of every stage-by-stage step (hydraMF_Mod_Stages): side 'F' right
    !< after FUSS's stage, what each 307 face hands its MOSE partner (Handed_Wall); side 'G' right before MOSE's
    !< stage, the bc%Tw and bc%mdot the partner blows with. A row "side n k i T_w mdot" per face (n: the step,
    !< counted by each side at its first stage; i: the face in FUSS bc order), 17 significant digits, written by
    !< root, which opens the file at its first row (no file on the per-solver path) and flushes it at every call:
    !< whatever ends the run, the file is complete to the last stage written. -0 where the rank does not hold the
    !< value: the sum over the ranks is the holder's value bit for bit (x + -0 = x, +0 included).
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use hydraMF_Mod_CouplingExchange, only: partner_of_FUSS_bc
    use FUSS_Mod_MPI,          only: FUSS_is_local_block => is_local_block, mpi_reduce_sum_r8_array, mpi_is_root
    use MOSE_Mod_MPI,          only: MOSE_is_local_block => is_local_block
    implicit none
    character(len=1),       intent(in) :: side   !< 'F': after FUSS's stage; 'G': before MOSE's
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    integer, intent(in) :: level, k
    ! Local
    real(R8), allocatable :: v(:,:)
    integer :: i, j, n, s, ios

    if ( n_ablating == 0 .or. .not. allocated(ho_file) ) return
    s = 1
    if ( side == 'G' ) s = 2
    if ( k == 1 ) ho_step(s) = ho_step(s) + 1
    allocate ( v(2,n_ablating) )
    v = -0d0
    n = 0
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      n = n + 1
      if ( side == 'F' ) then
        if ( FUSS_is_local_block ( FUSS_domain % bc(i) % b ) ) v(:,n) = Handed_Wall ( FUSS_domain, i )
      else
        j = partner_of_FUSS_bc ( level, i )
        if ( MOSE_is_local_block ( MOSE_domain % bc(j) % b ) ) &
          v(:,n) = [ MOSE_domain % bc(j) % Tw, MOSE_domain % bc(j) % mdot ]
      endif
    enddo
    call mpi_reduce_sum_r8_array ( v, 2*n_ablating )
    if ( .not. mpi_is_root ) return
    if ( .not. ho_open ) then
      open ( newunit=ho_unit, file=ho_file, status='replace', action='write', iostat=ios )
      if ( ios /= 0 ) call Stop_Ablation ( 'cannot write '//ho_file//' ([HYDRA-Ablation] handover-dump)' )
      ho_open = .true.
      write (ho_unit,'(A)') '// hydra-MF [HYDRA-Ablation] handover-dump: the coupled ablating walls (FUSS 307) at '// &
                            'every stage of the stage-by-stage step'
      write (ho_unit,'(A)') '// F: the T_w and mdot FUSS''s stage gave, as handed to MOSE; G: those MOSE''s stage '// &
                            'blows with'
      write (ho_unit,'(A)') '// side n k i T_w mdot   (n the step, k the stage, i the face in FUSS bc order; SI)'
    endif
    do n = 1, n_ablating
      write (ho_unit,'(A,3(1X,I0),2(1X,ES24.16E3))') side, ho_step(s), k, n, v(:,n)
    enddo
    flush ( ho_unit )

  end subroutine Ablation_Handover


  subroutine Hand_To_Partners ( FUSS_domain, MOSE_domain, level )
    !< ef_face, T_w and mdot_pg of each 307 face (filled where the face's FUSS block is), to the
    !< rank that holds its MOSE partner's block (exchange_ablation_F2M), and there into the
    !< partner's bc%Tw and bc%mdot.
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use hydraMF_Mod_CouplingExchange, only: partner_of_FUSS_bc, exchange_ablation_F2M
    use MOSE_Mod_MPI,          only: MOSE_is_local_block => is_local_block
    implicit none
    type(FUSS_domain_type), intent(in)    :: FUSS_domain
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
    integer, intent(in) :: level
    ! Local
    integer :: i, j

    call exchange_ablation_F2M ( ef_face, level )
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      j = partner_of_FUSS_bc ( level, i )
      if ( .not. MOSE_is_local_block ( MOSE_domain % bc(j) % b ) ) cycle
      MOSE_domain % bc(j) % Tw   = ef_face(1,i)
      MOSE_domain % bc(j) % mdot = ef_face(2,i)
    enddo

  end subroutine Hand_To_Partners


  integer function Ablation_Stage_Iterations ()
    !< [HYDRA-Ablation] stage-iterations of the run: 0 without a 307 face
    implicit none
    Ablation_Stage_Iterations = 0
    if ( n_ablating > 0 ) Ablation_Stage_Iterations = n_iter_max
  end function Ablation_Stage_Iterations


  subroutine Ablation_Iterate_Begin ( FUSS_domain, k, more )
    !< After FUSS's Shared_Step_Stage_Open of stage k (stage-iterations), where each 307 face's FUSS
    !< block is: its first point, x0 = the T_w its partner held when the stage's coefficient was taken (ws_face) and
    !< f0 = T_F0 - x0, T_F0 FUSS's wall temperature of that evaluation (Tw_prev of its row); done when |f0| <= seb-tol x0. The
    !< bracket of the root holds the trials evaluated so far only: f decreases with x (f' = m - 1, m < 1),
    !< so f > 0 puts the root above x, f < 0 below. more: a face of some rank is not done (every rank
    !< takes as many retries: they are collective). Stage 1 starts the step's counts.
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use FUSS_Config_Types_m,   only: FUSS_obj_ablation => obj_ablation
    use FUSS_Mod_MPI,          only: FUSS_is_local_block => is_local_block, mpi_allreduce_sum_r8
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    integer, intent(in)  :: k
    logical, intent(out) :: more
    ! Local
    integer  :: i
    real(R8) :: nact, gact

    if ( k == 1 ) then
      it_sum = 0d0 ; it_cnt = 0d0 ; it_maxr = 0d0 ; it_capped = 0d0 ; it_res = 0d0 ; it_mneg = 0d0
    endif
    nact = 0d0
    do i = 1, FUSS_domain % nbound
      it_done(i) = .true.
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      if ( .not. FUSS_is_local_block ( FUSS_domain % bc(i) % b ) ) cycle
      it_x(i)  = ws_face(1,i)
      it_f(i)  = FUSS_domain % bca(FUSS_domain % bc(i) % aux) % Tw_prev - it_x(i)
      it_lo(i) = -huge(1d0)
      it_hi(i) =  huge(1d0)
      if ( it_f(i) > 0d0 ) it_lo(i) = it_x(i)
      if ( it_f(i) < 0d0 ) it_hi(i) = it_x(i)
      it_n(i)  = 0
      it_stall(i) = .false.
      call Iterate_Finite ( FUSS_domain, i, it_x(i), it_f(i) )
      it_done(i)  = abs(it_f(i)) <= FUSS_obj_ablation % seb_tol * abs(it_x(i))
      if ( .not. it_done(i) ) nact = nact + 1d0
    enddo
    call mpi_allreduce_sum_r8 ( nact, gact )
    more = gact > 0d0

  end subroutine Ablation_Iterate_Begin


  subroutine Ablation_Iterate_Trial ( FUSS_domain, MOSE_domain, level )
    !< The next trial T_w of every face not done (where its FUSS block is): at the first retry x0 + f0/2 (the midpoint
    !< of x0 and T_F0; the root when m = -1), then the secant through the last two trials (x + f/2 when its
    !< denominator is 0), the bracket's midpoint once the bracket has both ends and the secant leaves it or the last
    !< retry did not halve |f|; x + f/2 for a trial that is not > 0. Every face's trial (a done face keeps its own)
    !< to its MOSE partner's bc%Tw (Hand_To_Partners;
    !< ef_face(2,:) keeps the mass flux the last Ablation_To_MOSE handed, which the partners hold). The caller then
    !< takes the coefficients at those T_w (Gas_To_Solid with retry, hydraMF_Mod_Stages, where the exchange passes
    !< the order test of the stages): the partners' gas state is that of stage k, unchanged.
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use FUSS_Mod_MPI,          only: FUSS_is_local_block => is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: FUSS_domain
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
    integer, intent(in) :: level
    ! Local
    integer  :: i
    real(R8) :: xn, den
    logical  :: two

    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      if ( .not. FUSS_is_local_block ( FUSS_domain % bc(i) % b ) ) cycle
      if ( .not. it_done(i) ) then
        xn = it_x(i) + 0.5d0 * it_f(i)
        if ( it_n(i) > 0 ) then
          den = it_f(i) - it_fp(i)
          if ( den /= 0d0 ) xn = it_x(i) - it_f(i) * ( it_x(i) - it_xp(i) ) / den
          two = it_lo(i) > -huge(1d0) .and. it_hi(i) < huge(1d0)
          if ( two ) then
            if ( it_stall(i) .or. .not. ( xn > it_lo(i) .and. xn < it_hi(i) ) ) xn = 0.5d0 * ( it_lo(i) + it_hi(i) )
          endif
          if ( .not. ( xn > 0d0 ) ) xn = it_x(i) + 0.5d0 * it_f(i)
        endif
        call Iterate_Finite ( FUSS_domain, i, xn, it_f(i) )
        it_xp(i) = it_x(i)
        it_fp(i) = it_f(i)
        it_x(i)  = xn
        it_n(i)  = it_n(i) + 1
      endif
      ef_face(1,i) = it_x(i)
    enddo
    call Hand_To_Partners ( FUSS_domain, MOSE_domain, level )

  end subroutine Ablation_Iterate_Trial


  subroutine Ablation_Iterate_Test ( FUSS_domain, more )
    !< After FUSS's Shared_Step_Stage_Retry: f = T_F - x of every face not done, the bracket narrowed by its sign
    !< (f > 0: the root lies above x), the stall flag, done when |f| <= seb-tol x. more as Ablation_Iterate_Begin.
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use FUSS_Config_Types_m,   only: FUSS_obj_ablation => obj_ablation
    use FUSS_Mod_MPI,          only: FUSS_is_local_block => is_local_block, mpi_allreduce_sum_r8
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    logical, intent(out) :: more
    ! Local
    integer  :: i
    real(R8) :: f, nact, gact

    nact = 0d0
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      if ( .not. FUSS_is_local_block ( FUSS_domain % bc(i) % b ) ) cycle
      if ( it_done(i) ) cycle
      f = FUSS_domain % bca(FUSS_domain % bc(i) % aux) % Tw_prev - it_x(i)
      call Iterate_Finite ( FUSS_domain, i, it_x(i), f )
      if ( f > 0d0 ) then
        it_lo(i) = max ( it_lo(i), it_x(i) )
      elseif ( f < 0d0 ) then
        it_hi(i) = min ( it_hi(i), it_x(i) )
      endif
      it_stall(i) = abs(f) > 0.5d0 * abs(it_f(i))
      it_f(i)     = f
      it_done(i)  = abs(f) <= FUSS_obj_ablation % seb_tol * abs(it_x(i))
      if ( .not. it_done(i) ) nact = nact + 1d0
    enddo
    call mpi_allreduce_sum_r8 ( nact, gact )
    more = gact > 0d0

  end subroutine Ablation_Iterate_Test


  subroutine Ablation_Iterate_End ( FUSS_domain )
    !< After the stage's last retry: the step's counts (retries, face-stages, the most retries, faces at the cap, the
    !< largest |f|/T_w, the most negative factor m of the last two trials of each face), and once per run a warning when
    !< faces reached the cap without seb-tol: such a stage goes on with its last values, and the report counts them
    !< (capped).
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use FUSS_Mod_MPI,          only: FUSS_is_local_block => is_local_block, mpi_allreduce_sum_r8, mpi_is_root
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    ! Local
    integer  :: i
    real(R8) :: ncap, gcap

    ncap = 0d0
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      if ( .not. FUSS_is_local_block ( FUSS_domain % bc(i) % b ) ) cycle
      it_sum  = it_sum + real(it_n(i), R8)
      it_cnt  = it_cnt + 1d0
      it_maxr = max ( it_maxr, real(it_n(i), R8) )
      if ( .not. it_done(i) ) ncap = ncap + 1d0
      if ( it_x(i) > 0d0 ) it_res = max ( it_res, abs(it_f(i)) / it_x(i) )
      ! the exchange's factor m = 1 + df/dx from the last two trials (the secant's slope): below -1 one exchange per
      ! stage would not settle
      if ( it_n(i) > 0 .and. it_x(i) /= it_xp(i) ) &
        it_mneg = max ( it_mneg, -( 1d0 + ( it_f(i) - it_fp(i) ) / ( it_x(i) - it_xp(i) ) ) )
    enddo
    it_capped = it_capped + ncap
    call mpi_allreduce_sum_r8 ( ncap, gcap )
    if ( gcap > 0d0 .and. .not. it_warned ) then
      if ( mpi_is_root ) write (*,'(A,I0,A,I0,A)') ' [WARNING] hydra 307: on ', nint(gcap), ' face(s) the exchange '// &
        'of a stage did not reach [FUSS-Ablation] seb-tol in ', n_iter_max, ' retries ([HYDRA-Ablation] '// &
        'stage-iterations): the stage goes on with the last values; the report counts such face-stages (capped)'
      it_warned = .true.
    endif

  end subroutine Ablation_Iterate_End


  subroutine Iterate_Finite ( FUSS_domain, i, x, f )
    !< stage-iterations, where 307 face i's FUSS block is: the trial wall temperature x of the face's exchange and
    !< f = T_F - x (T_F FUSS's wall temperature for the coefficient taken at x) must be finite numbers. The tests of
    !< the iteration are comparisons, false on NaN: the retries would go on to the cap, handing the NaN to the MOSE
    !< partner at each. A value that is not finite stops the run here, before it is handed on (Ablation_Iterate_Begin
    !< and _Test check x and f, Ablation_Iterate_Trial the new trial); the rank that stops ends every rank
    !< (Stop_Ablation).
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    integer,  intent(in) :: i
    real(R8), intent(in) :: x, f
    ! Local
    character(len=160) :: msg

    if ( ieee_is_finite(x) .and. ieee_is_finite(f) ) return
    write ( msg, '(A,5(1X,I0),A,ES12.4,A,ES12.4)' ) 'face (b i j k f)', FUSS_domain % bc(i) % b, FUSS_domain % bc(i) % i, &
      FUSS_domain % bc(i) % j, FUSS_domain % bc(i) % k, FUSS_domain % bc(i) % f, ': trial T_w', x, ', T_FUSS - T_w', f
    call Stop_Ablation ( '[HYDRA-Ablation] stage-iterations: a wall temperature of the iterated exchange is not a '// &
                         'finite number at the 307 '//trim(msg) )

  end subroutine Iterate_Finite


  subroutine Report_Ablation_Coupling ( FUSS_domain, MOSE_domain, level, n_couple, hydra_time )
    !< After a coupling step, every [HYDRA-Ablation] report-diter steps:
    !<  - the mass balance of the interface: the gas the 307 faces hand their partners (Handed_Wall:
    !<    FUSS's mdot_pg, type 1's of the last stage) and the mass flux their partners passed in MOSE's
    !<    step (bc%mdot_blown), both summed with MOSE's face areas [kg/s], and how many faces draw gas in
    !<    (suction);
    !<  - the energy balance beside it [W]: what FUSS's residual removed
    !<    with that gas (bc%edot_pg = h_g(p_w, T_w) mdot_pg, which FUSS's pressure solve records: under type 1
    !<    FUSS records none on the face and this term is 0) and what MOSE's partners took in,
    !<    mdot_blown h_M, h_M = the enthalpy of the blown gas at the partner's T_w when it blew,
    !<    of the boundary cell's gas when it sucked, + enthalpy-datum;
    !<  - the largest relative change over the step of T_w and of rho_e u_e C_H (a
    !<    proxy for the thesis's inter-loop variation, 10 % and 4-5 %), and last on
    !<    the line that of MOSE's coefficient before the relaxation, |C_MOSE - C_last| / C_last (a
    !<    held face 0): with coefficient-relaxation omega < 1 the other is omega times it.
    !< t is hydra's clock, FUSS's in the loose mode (hydra not time-accurate: FUSS steps on its own).
    !< Under MPI the changes and the suction count are taken where each face's FUSS block is and
    !< reduced; the sums are added on root, in FUSS bc order, from every face's terms.
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: nsc
    use MOSE_Lib_BC_Fluxes_GSI_Coupled, only: Coupled_Face_Area, Mixture_Enthalpy, Pyrolysis_Gas
    use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot
    use hydra_Config_Types_m,  only: hydra_obj_ablation, hydra_obj_sim_param
    use hydraMF_Mod_CouplingExchange, only: partner_of_FUSS_bc
    use FUSS_Mod_MPI,          only: mpi_is_root, mpi_reduce_sum_r8_array, mpi_allreduce_max_r8, &
                                     FUSS_is_local_block => is_local_block
    use MOSE_Mod_MPI,          only: MOSE_is_local_block => is_local_block
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    integer,  intent(in) :: level
    integer,  intent(in) :: n_couple
    real(R8), intent(in) :: hydra_time
    ! Local
    integer  :: i, j, k, n_suck, Bm, n_held
    real(R8) :: Tw, dTw, dC, dCr, A, sF, sM, rel, eF, eM, relE, hM, t, rho, Rgas, d, counts(2), hw(2), its(3), itm, itr, itn
    real(R8) :: stp(6)
    character(len=96) :: tail
    real(R8), allocatable :: term(:,:)

    if ( n_ablating == 0 ) return

    ! The iteration's counts and the faces held of the step that ends here, taken and set to 0 for the next: a step
    ! that makes no exchange (coupling-wall false, FUSS-iter = 0, or a solver at its end, TODO = 3) iterates no stage
    ! and holds no face: its line ends without the counts, and with held 0
    stp = [ it_sum, it_cnt, it_capped, it_maxr, it_res, it_mneg ]
    it_sum = 0d0 ; it_cnt = 0d0 ; it_capped = 0d0 ; it_maxr = 0d0 ; it_res = 0d0 ; it_mneg = 0d0
    n_held = n_hold ; n_hold = 0

    ! Where each face's FUSS block is: the changes over the step, then this step's T_w and
    ! coefficient become the last ones
    dTw = 0d0 ; dC = 0d0 ; dCr = 0d0 ; n_suck = 0
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      if ( .not. FUSS_is_local_block ( FUSS_domain % bc(i) % b ) ) cycle
      hw = Handed_Wall ( FUSS_domain, i )
      if ( hw(2) < 0d0 ) n_suck = n_suck + 1
      Tw = FUSS_domain % bca(FUSS_domain % bc(i) % aux) % Tw_prev
      if ( Tw_last(i) > 0d0 ) dTw = max ( dTw, abs(Tw - Tw_last(i)) / Tw_last(i) )
      if ( C_last(i)  > 0d0 ) dC  = max ( dC,  abs(C_now(i) - C_last(i)) / C_last(i) )
      if ( C_last(i)  > 0d0 ) dCr = max ( dCr, abs(C_raw(i) - C_last(i)) / C_last(i) )
      Tw_last(i) = Tw
      C_last(i)  = C_now(i)
    enddo
    C_last_set = .true.
    if ( hydra_obj_ablation % report_diter <= 0 ) return
    if ( mod(n_couple, hydra_obj_ablation % report_diter) /= 0 ) return

    ! The terms of every face, each from the rank that holds the block it comes from: the mass flux
    ! handed and edot_pg from the FUSS block, the area, mdot_blown and h_M from the MOSE partner's.
    ! -0 elsewhere, so that the sum over the ranks is the holder's value bit for bit
    ! (x + -0 = x, +0 included); root adds the faces up in FUSS bc order, as one rank does.
    allocate ( term(5,n_ablating) )
    term = -0d0
    k = 0
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      k = k + 1
      if ( FUSS_is_local_block ( FUSS_domain % bc(i) % b ) ) then
        hw = Handed_Wall ( FUSS_domain, i )
        term(1:2,k) = [ hw(2), FUSS_domain % bc(i) % edot_pg ]
      endif
      j  = partner_of_FUSS_bc ( level, i )
      Bm = MOSE_domain % bc(j) % b
      if ( .not. MOSE_is_local_block ( Bm ) ) cycle
      A  = Coupled_Face_Area ( MOSE_domain % bc(j) % i, MOSE_domain % bc(j) % j, MOSE_domain % bc(j) % k, &
                               MOSE_domain % bc(j) % f, MOSE_domain % blk(Bm) )
      hM = 0d0
      if ( MOSE_domain % bc(j) % mdot_blown > 0d0 ) then
        hM = Mixture_Enthalpy ( MOSE_domain % bc(j) % Tw, Pyrolysis_Gas ( MOSE_domain % bc(j) % Tw ) ) &
             + hydra_obj_ablation % enthalpy_datum
      elseif ( MOSE_domain % bc(j) % mdot_blown < 0d0 ) then
        call co_rotot_Rtot ( MOSE_domain % blk(Bm) % P(1:nsc, MOSE_domain % bc(j) % i, MOSE_domain % bc(j) % j, &
                                                         MOSE_domain % bc(j) % k), rho, Rgas )
        hM = Mixture_Enthalpy ( MOSE_domain % bc(j) % Tw, MOSE_domain % blk(Bm) % P(1:nsc, MOSE_domain % bc(j) % i, &
                                MOSE_domain % bc(j) % j, MOSE_domain % bc(j) % k) / rho ) &
             + hydra_obj_ablation % enthalpy_datum
      endif
      term(3:5,k) = [ A, MOSE_domain % bc(j) % mdot_blown, hM ]
    enddo
    call mpi_reduce_sum_r8_array ( term, 5*n_ablating )
    counts = [ real(n_suck, R8), real(n_held, R8) ]
    call mpi_reduce_sum_r8_array ( counts, 2 )
    d = dTw ; call mpi_allreduce_max_r8 ( d, dTw )
    d = dC  ; call mpi_allreduce_max_r8 ( d, dC )
    d = dCr ; call mpi_allreduce_max_r8 ( d, dCr )
    ! stage-iterations: retries per face-stage over the step, the most, the face-stages at the cap,
    ! the largest |T_F - T_w|/T_w left, the most negative exchange factor m of the faces that retried (0: none was
    ! negative, or none retried); nothing on the line of a step that iterated no stage (stage-iterations = 0, or
    ! each solver took its own stages: its(2), the face-stages of the step, is then 0 on root, which writes)
    tail = ''
    if ( n_iter_max > 0 ) then
      its = stp(1:3)
      call mpi_reduce_sum_r8_array ( its, 3 )
      d = stp(4) ; call mpi_allreduce_max_r8 ( d, itm )
      d = stp(5) ; call mpi_allreduce_max_r8 ( d, itr )
      d = stp(6) ; call mpi_allreduce_max_r8 ( d, itn )
      if ( its(2) > 0d0 ) &
        write (tail,'(A,I0,A,F7.3,A,I0,A,ES9.2,A,ES10.2)') '  iter max ', nint(itm), ' mean ', its(1) / its(2), &
          ' capped ', nint(its(3)), ' res ', itr, ' m min ', 0d0 - itn
    endif
    if ( .not. mpi_is_root ) return

    sF = 0d0 ; sM = 0d0 ; eF = 0d0 ; eM = 0d0
    do k = 1, n_ablating
      sF = sF + term(1,k) * term(3,k)
      sM = sM + term(4,k) * term(3,k)
      eF = eF + term(2,k) * term(3,k)
      eM = eM + term(4,k) * term(5,k) * term(3,k)
    enddo
    rel = 0d0
    if ( sF /= 0d0 .or. sM /= 0d0 ) rel = abs(sF - sM) / max ( abs(sF), abs(sM) )
    relE = 0d0
    if ( eF /= 0d0 .or. eM /= 0d0 ) relE = abs(eF - eM) / max ( abs(eF), abs(eM) )
    t = hydra_time
    if ( .not. hydra_obj_sim_param % time_accurate ) t = FUSS_domain % time
    write (*,'(A,I0,A,ES14.7,A,ES10.3,A,ES10.3,A,I0,A,ES16.9,A,ES16.9,A,ES9.2,A,I0,A,ES23.15E3,A,ES23.15E3,A,ES9.2,'// &
             'A,ES10.3,A)') &
      ' [hydra 307] step ', n_couple, '  t ', t, &
      '  max dTw/Tw ', dTw, '  max d(rhoeUeCH)/rhoeUeCH ', dC, '  held ', nint(counts(2)), &
      '  mass FUSS ', sF, ' MOSE ', sM, ' kg/s (rel ', rel, ')  suction ', nint(counts(1)), &
      '  energy FUSS ', eF, ' MOSE ', eM, ' W (rel ', relE, ')  max dC_raw/C ', dCr, trim(tail)

  end subroutine Report_Ablation_Coupling


  subroutine Check_Interface_Energy ( FUSS_domain, dh_max )
    !< Setup: for each material under a 307 face, the largest |h_g(p_w, T) - (h_MOSE(T, y_pg(T)) +
    !< enthalpy-datum)| over the integer temperatures both tables cover, h_g from FUSS's gas
    !< table at the face's initial wall pressure (bc%pw: [FUSS-Darcy] p-wall), h_MOSE from
    !< MOSE's thermo.dat, y_pg(T) the blown gas at T (Pyrolysis_Gas); printed with its
    !< temperature and refused above dh_max (< 0: no bound). A [MOSE-Coupled-Wall]
    !< pyrolysis-gas-file must cover those temperatures, from the gas table's first to its last
    !< (or MOSE's thermo's, the narrower): FUSS stops a face whose T_w leaves its gas table, so
    !< every T_w at which a face blows is then in the file, and MOSE never clamps it.
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use FUSS_Config_Types_m,   only: obj_pyrolysis
    use FUSS_Lib_Pyrolysis,    only: Gas_State
    use MOSE_Config_Types_m,   only: MOSE_obj_coupled_wall => obj_coupled_wall
    use MOSE_Lib_BC_Fluxes_GSI_Coupled, only: Mixture_Enthalpy, Pyrolysis_Gas
    use FLINT_Lib_Thermodynamic, only: Tmin_th => Tmin, Tmax_th => Tmax
    use hydra_Config_Types_m,  only: hydra_obj_ablation
    use FUSS_Mod_MPI,          only: mpi_is_root, mpi_allreduce_sum_r8_array, FUSS_is_local_block => is_local_block
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    real(R8), intent(in) :: dh_max
    ! Local
    integer  :: i, k, m, iT, Tlo, Thi, T_at, n
    real(R8) :: p_ref, W, h_g, mu, dh, dh_at, worst
    character(len=512) :: msg
    character(len=:), allocatable :: what
    logical  :: from_file
    logical, allocatable :: done(:)
    real(R8), allocatable :: mat_face(:)

    from_file = allocated ( MOSE_obj_coupled_wall % pyrolysis_gas_T )
    what = 'pyrolysis-gas'
    if ( from_file ) what = 'pyrolysis-gas-file'

    if ( .not. allocated(obj_pyrolysis % mat) ) return
    ! The material under every 307 face on every rank, from the rank that holds its block
    ! (one holder per face: the sum is its value), so that every rank checks and refuses alike
    allocate ( mat_face(n_ablating) )
    mat_face = 0d0
    k = 0
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      k = k + 1
      if ( FUSS_is_local_block ( FUSS_domain % bc(i) % b ) ) &
        mat_face(k) = FUSS_domain % blk(FUSS_domain % bc(i) % b) % matID(FUSS_domain % bc(i) % i, FUSS_domain % bc(i) % j, &
                                                                         FUSS_domain % bc(i) % k)
    enddo
    call mpi_allreduce_sum_r8_array ( mat_face, n_ablating )
    allocate ( done(size(obj_pyrolysis % mat)) )
    done = .false.
    k = 0
    do i = 1, FUSS_domain % nbound
      if ( FUSS_domain % bc(i) % type /= 307 ) cycle
      k = k + 1
      m = nint ( mat_face(k) )
      if ( m < 1 .or. m > size(done) ) cycle
      if ( done(m) .or. obj_pyrolysis % mat(m) % Np == 0 ) cycle
      done(m) = .true.
      p_ref = FUSS_domain % bc(i) % pw
      Tlo = max ( obj_pyrolysis % mat(m) % Tlo_g, Tmin_th )
      Thi = min ( obj_pyrolysis % mat(m) % Thi_g - 1, Tmax_th - 1 )
      if ( from_file ) then
        n = size ( MOSE_obj_coupled_wall % pyrolysis_gas_T )
        if ( MOSE_obj_coupled_wall % pyrolysis_gas_T(1) > dble(Tlo) .or. &
             MOSE_obj_coupled_wall % pyrolysis_gas_T(n) < dble(Thi + 1) ) then
          write ( msg, '(A,F0.3,A,F0.3,A,I0,A,I0,A)' ) ' covers T ', MOSE_obj_coupled_wall % pyrolysis_gas_T(1), '..', &
            MOSE_obj_coupled_wall % pyrolysis_gas_T(n), ' K; it must cover ', Tlo, '..', Thi + 1, ' K'
          call Stop_Ablation ( '[MOSE-Coupled-Wall] pyrolysis-gas-file '//trim(MOSE_obj_coupled_wall % pyrolysis_gas_file)// &
                               trim(msg)//', the gas table of material '//trim(obj_pyrolysis % mat(m) % name)// &
                               ' within MOSE''s thermo (FUSS stops a face whose T_w leaves that table)' )
        endif
      endif
      worst = -1d0 ; T_at = Tlo ; dh_at = 0d0
      do iT = Tlo, Thi
        call Gas_State ( m, p_ref, dble(iT), W, h_g, mu )
        dh = h_g - ( Mixture_Enthalpy ( dble(iT), Pyrolysis_Gas ( dble(iT) ) ) + hydra_obj_ablation % enthalpy_datum )
        if ( abs(dh) > worst ) then
          worst = abs(dh) ; T_at = iT ; dh_at = dh
        endif
      enddo
      if ( worst < 0d0 ) cycle
      write ( msg, '(A,ES12.4,A,I0,A,ES12.4,A,I0,A,I0,A)' ) 'h_g(FUSS) - h_MOSE('//what//') - datum: largest ', dh_at, &
        ' J/kg at ', T_at, ' K (p_w ', p_ref, ' Pa, T ', Tlo, '..', Thi, ' K)'
      if ( mpi_is_root ) write (*,'(A)') ' [hydra] interface energy, material '//trim(obj_pyrolysis % mat(m) % name)// &
                                         ': '//trim(msg)
      if ( dh_max >= 0d0 .and. worst > dh_max ) &
        call Stop_Ablation ( 'material '//trim(obj_pyrolysis % mat(m) % name)//': '//trim(msg)// &
                             ' exceeds [HYDRA-Ablation] energy-mismatch-max' )
    enddo

  end subroutine Check_Interface_Energy


  pure integer function Count_Values ( line ) result ( n )
    !< The values of a list-directed row: the runs of characters other than blanks, tabs and commas.
    implicit none
    character(len=*), intent(in) :: line
    ! Local
    integer :: c
    logical :: inside

    n = 0 ; inside = .false.
    do c = 1, len_trim(line)
      if ( index ( ' ,'//achar(9), line(c:c) ) > 0 ) then
        inside = .false.
      else if ( .not. inside ) then
        n = n + 1 ; inside = .true.
      endif
    enddo
  end function Count_Values


  subroutine Check_Relaxation ( stages, during_run )
    !< No under-relaxation in a time-accurate coupling: [HYDRA-Ablation] coefficient-relaxation below 1 (omega, read
    !< at setup) stops the run when [HYDRA-Parameters] time-accurate is true, stage by stage (stages: MOSE and FUSS
    !< advance together) or on the per-solver path. Called by Setup_Ablation_Coupling, and by Ablation_To_FUSS
    !< before every exchange, where the factor would act (during_run; stages: its stage argument is there). The
    !< setup's call stops a run that starts time-accurate; the exchange's then stops one whose time-accurate became
    !< true during the run (hydra-MF reads input.ini again every [HYDRA-IO] ini-diter coupling steps), and the
    !< message says so. A run without a 307 face has omega = 1 (Setup_Ablation_Coupling refuses another value
    !< there). A rank that stops ends every rank (Stop_Ablation).
    use hydra_Config_Types_m, only: hydra_obj_sim_param
    implicit none
    logical, intent(in), optional :: stages      !< MOSE and FUSS advance stage by stage (hydraMF_Mod_Stages)
    logical, intent(in)           :: during_run  !< called during the run, before an exchange
    ! Local
    character(len=:), allocatable :: changed
    logical :: staged

    if ( .not. ( omega < 1d0 ) ) return
    staged = .false.
    if ( present(stages) ) staged = stages
    changed = ''
    if ( during_run ) changed = '; [HYDRA-Parameters] time-accurate became true during the run (hydra-MF reads '// &
                                'input.ini again every [HYDRA-IO] ini-diter coupling steps)'
    if ( staged ) &
      call Stop_Ablation ( '[HYDRA-Ablation] coefficient-relaxation must be 1 when MOSE and FUSS advance stage by '// &
                           'stage (time-accurate, the same RK2 or RK3): each stage takes the coefficient of the '// &
                           'gas''s stage as it is'//changed )
    if ( hydra_obj_sim_param % time_accurate ) &
      call Stop_Ablation ( '[HYDRA-Ablation] coefficient-relaxation must be 1 in a time-accurate run '// &
                           '([HYDRA-Parameters] time-accurate = true): it is accepted only when the coupling is not '// &
                           'time-accurate (MOSE steady between the exchanges)'//changed )

  end subroutine Check_Relaxation


  subroutine Stop_Ablation ( message )
    !< A refusal: the message, then exit code 1 (fuss_abort: every rank ends with it under MPI,
    !< a plain error stop 1 on one process).
    use FUSS_Mod_MPI, only: fuss_abort
    implicit none
    character(len=*), intent(in) :: message
    write (*,'(A)') ' [ERROR] hydra: '//trim(message)
    call fuss_abort ( 1 )
  end subroutine Stop_Ablation

end module hydraMF_Lib_Ablation
