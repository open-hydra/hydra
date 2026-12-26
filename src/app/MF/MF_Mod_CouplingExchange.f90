!>@brief Cross-solver (FUSS <-> MOSE) MPI exchange for type(103) coupling BCs.
!>
!> For each BC of type(103 the "primary" block (Bm) belongs to one solver
!> while the "secondary" block (Bs) belongs to the OTHER solver. When the
!> two blocks are owned by different MPI ranks (in their respective solver
!> partitions), the primary-side rank needs data about the secondary-side
!> cell (Is,Js,Ks) and its surrounding coupling stencil.
!>
!> Payloads bundled per BC entry:
!>   - FUSS recv (data from MOSE-side Bs):
!>       Tg(1..gc_)           [gc_ reals: T of the cells across the face]
!>       A, Teff              [2 reals: half of the interface balance of the MOSE
!>                             face, hydraMF_Lib_Metrics, computed by the MOSE owner]
!>       P(1:nsc, Is,Js,Ks)   [nsc reals, needed by FUSS wall-T routine]
!>   - MOSE recv (data from FUSS-side Bs):
!>       Pg(1, 1..gc_)        [gc_ reals]
!>       A, Teff              [2 reals, of the FUSS face, computed by the FUSS owner]
!>       matID(Is,Js,Ks)      [1 real, needed by MOSE wall-T routine]
!>   - coupled ablating wall (FUSS 307, two directions of its own, hydraMF_Lib_Ablation):
!>       MOSE -> FUSS: T_w, q_w, p_w of the MOSE partner   [NAB_M2F reals]
!>       FUSS -> MOSE: T_w, mdot_pg of the 307 face         [NAB_F2M reals]
!>
!> The schedule is built once per MG level (both solvers share BC ordering
!> because both read the same hydra inifile on every rank). Exchanges are
!> aggregated per remote rank with non-blocking point-to-point MPI.
!>
!> In serial mode (USE_MPI not defined), all routines are cheap no-ops; the
!> existing Fill_Coupled_Ghost_Cell and wall-T routines continue to work
!> because every BC is local-local.
module hydraMF_Mod_CouplingExchange
#ifdef USE_MPI
  use mpi
#endif
  use iso_fortran_env, only: R8 => real64, I4 => int32
  use FUSS_Advanced_Types_m, only: FUSS_domain_type
  use MOSE_Advanced_Types_m, only: MOSE_domain_type
  use FUSS_Mod_MPI, only: FUSS_block_owner => block_owner, &
                          FUSS_is_local_block => is_local_block
  use MOSE_Mod_MPI, only: MOSE_block_owner => block_owner, &
                          MOSE_is_local_block => is_local_block, &
                          mpi_rank_, mpi_size_, check_mpi_error
  use hydra_Global_m, only: gc_

  implicit none
  private

  public :: build_coupling_schedule
  public :: cleanup_coupling_schedule
  public :: exchange_coupling_Tg_P
  public :: exchange_coupling_Pg_matID
  public :: exchange_coupling_reverse_flux_FUSS
  public :: exchange_coupling_reverse_flux_MOSE
  public :: partner_of_FUSS_bc, partner_of_MOSE_bc
  public :: is_FUSS_bc_local_local, is_MOSE_bc_local_local
  public :: get_F_remote_P, get_M_remote_matID
  public :: own103_FUSS, own103_MOSE
  public :: set_partner_half_FUSS, set_partner_half_MOSE
  public :: get_partner_half_FUSS, get_partner_half_MOSE
  public :: set_k_wall_MOSE, get_k_wall_MOSE, get_k_wall_FUSS, sync_k_fluid_wall
  public :: is_coupled_FUSS
  public :: exchange_ablation_M2F, exchange_ablation_F2M

  ! Reals of the half of the interface balance a partner face sends: A, Teff
  ! (hydraMF_Lib_Metrics). The in-plane gradient is not needed on a conforming face.
  integer, parameter :: NHALF103 = 2

  ! MPI message tags (distinct per direction + quantity)
  integer, parameter :: TAG_TG_P    = 7001
  integer, parameter :: TAG_PG_MID  = 7002
  integer, parameter :: TAG_RFLUX_F = 7003  ! reverse flux into MOSE%ext_flux(np)
  integer, parameter :: TAG_RFLUX_M = 7004  ! reverse flux into FUSS%ext_flux
  integer, parameter :: TAG_K_FLUID  = 7007  ! k_l+k_t at the coupled wall, MOSE -> FUSS
  integer, parameter :: TAG_AB_M2F   = 7009  ! coupled ablating wall, partner's wall state MOSE -> FUSS
  integer, parameter :: TAG_AB_F2M   = 7008  ! coupled ablating wall, what the face emits FUSS -> MOSE

  !> Reals per entry of the coupled ablating wall's two directions (hydraMF_Lib_Ablation):
  !> T_w, q_w, p_w of the MOSE partner; T_w and mdot_pg of the FUSS 307 face.
  integer, parameter, public :: NAB_M2F = 3
  integer, parameter, public :: NAB_F2M = 2

  !> Flags "the fluid side has not produced a wall conductivity yet": each wall
  !> routine then falls back to its own local estimate. Negative, so it can never
  !> be mistaken for a physical conductivity.
  real(R8), parameter, public :: K_WALL_UNSET = -1.0d0


  !> Entry on the primary-side ("recv") rank: local BC needing remote stencil data.
  type :: recv_entry_t
    integer :: bc_idx          !< local BC index (into *_domain%bc(:))
    integer :: remote_rank     !< rank owning the secondary block (other solver)
    integer :: remote_bs       !< secondary block id (global, in other solver)
  end type recv_entry_t

  !> Entry on the secondary-side ("send") rank: local Bs block serving a remote BC.
  !> Holds the metadata needed to compute the stencil locally (no blkm access).
  type :: send_entry_t
    integer :: global_bc_idx   !< index into the "primary" solver's BC array (for matching)
    integer :: remote_rank     !< rank owning the primary block (the destination)
    integer :: local_bs        !< secondary block id (local to this rank, in this solver)
    integer :: is, js, ks, fs
    integer :: d11, d12, d21, d22
  end type send_entry_t

  !> Per-rank aggregation (contiguous run of entries sharing the same remote rank).
  type :: rank_group_t
    integer :: rank   = -1
    integer :: offset = 0      !< 1-based start in entry list
    integer :: count  = 0
  end type rank_group_t

  !> One direction of a paired exchange (send-side OR recv-side view of the same flow).
  type :: dir_t
    integer :: n_entries = 0
    integer :: payload_per_entry = 0      !< reals per entry in this direction
    type(rank_group_t), allocatable :: groups(:)
    integer :: n_groups = 0
    real(R8), allocatable :: buf(:)
    integer,  allocatable :: reqs(:)
  end type dir_t

  type :: level_sched_t
    ! FUSS-primary BCs: FUSS owns Bm, needs data about MOSE Bs.
    type(dir_t) :: F_recv                 !< recv on FUSS-owner rank (Tg + P)
    type(recv_entry_t), allocatable :: F_recv_ent(:)
    type(dir_t) :: F_send                 !< send on MOSE-owner rank (pack from MOSE block)
    type(send_entry_t), allocatable :: F_send_ent(:)

    ! MOSE-primary BCs: MOSE owns Bm, needs data about FUSS Bs.
    type(dir_t) :: M_recv                 !< recv on MOSE-owner rank (Pg + matID)
    type(recv_entry_t), allocatable :: M_recv_ent(:)
    type(dir_t) :: M_send                 !< send on FUSS-owner rank (pack from FUSS block)
    type(send_entry_t), allocatable :: M_send_ent(:)

    ! Remote-received single-cell data, stored in BC-index-sized arrays so the
    ! wall-T routine can reuse them without touching the remote block directly.
    ! Allocated only on the FUSS-owner (for P_cell) and MOSE-owner (for matID_cell).
    real(R8), allocatable :: F_remote_P(:,:)     !< (nsc, FUSS%nbound), for type(103) only
    real(R8), allocatable :: M_remote_matID(:)   !< (MOSE%nbound),     for type(103) only

    ! Partner indices: for local BCs whose Bs is ALSO locally owned (same rank owns both
    ! the FUSS Bm and the partner MOSE Bm'), the reverse-flux update into partner%ext_flux
    ! can be done locally. Store the partner BC index; 0 means partner is remote (MPI path).
    integer, allocatable :: partner_of_FUSS(:)   !< (FUSS%nbound) -> MOSE bc idx (or 0)
    integer, allocatable :: partner_of_MOSE(:)   !< (MOSE%nbound) -> FUSS bc idx (or 0)

    ! Compact lists of the type(103) BC indices whose PRIMARY block this rank
    ! owns -- i.e. exactly the coupling work this rank has to do.
    !
    ! The coupling loops used to sweep the whole bc array on every rank and
    ! `cycle` past everything they did not own. That array is global and GROWS
    ! with the block count, because every cut manufactures type(101) split
    ! faces, while the type(103) work inside it is constant -- the interface is
    ! the same surface however the mesh is cut. So adding ranks lengthened the
    ! sweep while shrinking each rank's share of the useful work, and the
    ! coupling got slower with rank count instead of faster. Iterating these
    ! lists makes the cost proportional to what the rank owns.
    integer, allocatable :: own103_F(:)          !< FUSS bc indices, primary block local
    integer, allocatable :: own103_M(:)          !< MOSE bc indices, primary block local
    integer :: n_own103_F = 0                    !< used length of own103_F
    integer :: n_own103_M = 0                    !< used length of own103_M

    ! Per-entry reverse-flux scratch, in bc-index space because
    ! exchange_coupling_reverse_flux_* addresses it by bc index. Persistent: it
    ! used to be allocated and zeroed at global size on every call, almost all
    ! of it untouched. Every index the exchange reads is written by the same
    ! call, so it needs no clearing between steps.
    real(R8), allocatable :: rflux_F(:)          !< (FUSS%nbound)
    real(R8), allocatable :: rflux_M(:)          !< (MOSE%nbound)

    ! Remote reverse-flux exchange (same pairing as forward, but reversed direction and
    ! using a scalar accumulator per entry).
    type(dir_t) :: RF_FUSS_send   !< FUSS-owner sends -0.5*F_new_flux to MOSE-owner
    integer, allocatable :: RF_FUSS_send_peer(:)  !< peer MOSE bc idx (for matching); not always needed
    type(dir_t) :: RF_FUSS_recv   !< MOSE-owner receives (applied to MOSE partner ext_flux(np))
    integer, allocatable :: RF_FUSS_recv_mosebc(:) !< maps recv slot -> MOSE bc idx

    type(dir_t) :: RF_MOSE_send   !< MOSE-owner sends -0.5*M_new_flux(np) to FUSS-owner
    type(dir_t) :: RF_MOSE_recv   !< FUSS-owner receives (applied to FUSS partner ext_flux)
    integer, allocatable :: RF_MOSE_recv_fussbc(:) !< maps recv slot -> FUSS bc idx

    ! Half of the interface balance of the PARTNER face, (A, Teff) of
    ! hydraMF_Lib_Metrics, computed in the partner's own index frame with its own
    ! metric by the rank that owns the partner cell: in place for local-local
    ! entries (Fill_Coupled_Ghost_Cell), through exchange_coupling_Tg_P /
    ! exchange_coupling_Pg_matID otherwise. half_FUSSbc(:,i) is the MOSE face
    ! coupled to FUSS bc i, half_MOSEbc(:,i) the FUSS face coupled to MOSE bc i.
    real(R8), allocatable :: half_FUSSbc(:,:)   !< (NHALF103, FUSS%nbound)
    real(R8), allocatable :: half_MOSEbc(:,:)   !< (NHALF103, MOSE%nbound)

    ! TOTAL conductivity OF THE FLUID on the coupled wall FACE, k_l(p,T_wall) + k_t, as
    ! the MOSE-side wall routine evaluates it for its own heat flux. The solid has no
    ! such thing: this only weighs the fluid side of the interface temperature. Only the
    ! fluid solver can produce it (k_l is taken at the wall state and k_t comes from the
    ! turbulence model), so the one value computed there is mirrored onto the FUSS bc
    ! index space and BOTH wall routines -- and the fluid heat flux itself -- read it
    ! from here. That is what makes the two one-sided wall fluxes identical by
    ! construction instead of only when the property tables happen to be flat.
    ! The MOSEbc/FUSSbc suffix is the bc array the entry is indexed by, NOT whose
    ! conductivity it is. It is lagged by one BC_Coupled_Fluxes call (k_l and k_t both
    ! depend on Twall, which depends on them): unavoidable in a partitioned coupling,
    ! and harmless, since the wall coupling is already a fixed-point iteration.
    real(R8), allocatable :: k_fluid_wall_MOSEbc(:)   !< indexed on MOSE%nbound, W/(m K)
    real(R8), allocatable :: k_fluid_wall_FUSSbc(:)   !< indexed on FUSS%nbound, W/(m K)

    ! The coupled ablating wall (FUSS 307, hydraMF_Lib_Ablation): the values the two solvers
    ! hand each other across a 307 face whose FUSS block and MOSE partner block sit on
    ! different ranks. Same rank pairing and slot order as F_send/F_recv (a 307 face is a
    ! FUSS-primary entry like a 103 one), so the groups are copied from them; a 103 entry
    ! rides along unread. Built only when FUSS's bc.txt has a 307 face.
    type(dir_t) :: AB_M2F_send, AB_M2F_recv   !< MOSE owner sends the partner's wall state, FUSS owner receives
    type(dir_t) :: AB_F2M_send, AB_F2M_recv   !< FUSS owner sends what the face emits, MOSE owner receives

    logical :: built = .false.
  end type level_sched_t

  type(level_sched_t), allocatable, target :: levels(:)

contains


  !---------------------------------------------------------------------------
  !> Collect the type(103) BC indices whose primary block this rank owns, for
  !> each phase, plus the persistent reverse-flux scratch addressed by bc index.
  !>
  !> This is the only place that still walks the full bc array, and it runs once
  !> per multigrid level at setup rather than repeatedly per coupling step.
  subroutine build_own103_lists(FUSS_domain, MOSE_domain, L)
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(level_sched_t), intent(inout) :: L
    integer :: i, n

    ! --- FUSS ---
    n = 0
    do i = 1, FUSS_domain%nbound
      if (.not. is_coupled_FUSS(FUSS_domain%bc(i)%type)) cycle
      if (.not. owns_FUSS_primary(FUSS_domain, i)) cycle
      n = n + 1
    end do
    allocate(L%own103_F(max(n,1))); L%own103_F = 0
    L%n_own103_F = n
    n = 0
    do i = 1, FUSS_domain%nbound
      if (.not. is_coupled_FUSS(FUSS_domain%bc(i)%type)) cycle
      if (.not. owns_FUSS_primary(FUSS_domain, i)) cycle
      n = n + 1
      L%own103_F(n) = i
    end do

    ! --- MOSE ---
    n = 0
    do i = 1, MOSE_domain%nbound
      if (MOSE_domain%bc(i)%type /= 103) cycle
      if (.not. owns_MOSE_primary(MOSE_domain, i)) cycle
      n = n + 1
    end do
    allocate(L%own103_M(max(n,1))); L%own103_M = 0
    L%n_own103_M = n
    n = 0
    do i = 1, MOSE_domain%nbound
      if (MOSE_domain%bc(i)%type /= 103) cycle
      if (.not. owns_MOSE_primary(MOSE_domain, i)) cycle
      n = n + 1
      L%own103_M(n) = i
    end do

    allocate(L%rflux_F(max(FUSS_domain%nbound,1))); L%rflux_F = 0.0d0
    allocate(L%rflux_M(max(MOSE_domain%nbound,1))); L%rflux_M = 0.0d0
  end subroutine build_own103_lists


  !> Ownership of a BC's primary block. With no partition (serial build, or
  !> before partition_blocks has run) every block is this rank's.
  logical function owns_FUSS_primary(FUSS_domain, i) result(own)
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    integer, intent(in) :: i
    own = .true.
    if (.not. allocated(FUSS_block_owner)) return
    own = ( FUSS_block_owner(FUSS_domain%bc(i)%b) == mpi_rank_ )
  end function owns_FUSS_primary

  logical function owns_MOSE_primary(MOSE_domain, i) result(own)
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    integer, intent(in) :: i
    own = .true.
    if (.not. allocated(MOSE_block_owner)) return
    own = ( MOSE_block_owner(MOSE_domain%bc(i)%b) == mpi_rank_ )
  end function owns_MOSE_primary


  !> The FUSS coupling work this rank owns: count, bc indices, and the
  !> reverse-flux scratch. `n` is 0 and the pointers are unassociated when the
  !> schedule for `level` has not been built.
  subroutine own103_FUSS(level, n, idx, rflux)
    implicit none
    integer, intent(in) :: level
    integer, intent(out) :: n
    integer, pointer, intent(out) :: idx(:)
    real(R8), pointer, intent(out), optional :: rflux(:)
    type(level_sched_t), pointer :: L
    n = 0
    nullify(idx)
    if (present(rflux)) nullify(rflux)
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    L => levels(level)
    if (.not. allocated(L%own103_F)) return
    n = L%n_own103_F
    idx => L%own103_F
    if (present(rflux) .and. allocated(L%rflux_F)) rflux => L%rflux_F
  end subroutine own103_FUSS

  subroutine own103_MOSE(level, n, idx, rflux)
    implicit none
    integer, intent(in) :: level
    integer, intent(out) :: n
    integer, pointer, intent(out) :: idx(:)
    real(R8), pointer, intent(out), optional :: rflux(:)
    type(level_sched_t), pointer :: L
    n = 0
    nullify(idx)
    if (present(rflux)) nullify(rflux)
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    L => levels(level)
    if (.not. allocated(L%own103_M)) return
    n = L%n_own103_M
    idx => L%own103_M
    if (present(rflux) .and. allocated(L%rflux_M)) rflux => L%rflux_M
  end subroutine own103_MOSE


  !---------------------------------------------------------------------------
  !> Coupled interface entries (is_coupled_FUSS: 103 and the coupled ablating wall 307) whose
  !> solid block belongs to this rank.
  integer function count_owned_interface(FUSS_domain) result(n)
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    integer :: i

    n = 0
    do i = 1, FUSS_domain%nbound
      if (.not. is_coupled_FUSS(FUSS_domain%bc(i)%type)) cycle
      if (FUSS_block_owner(FUSS_domain%bc(i)%b) /= mpi_rank_) cycle
      n = n + 1
    end do
  end function count_owned_interface


  !---------------------------------------------------------------------------
  !> Build the cross-solver coupling schedule for one MG level.
  !> Idempotent on built=.true.  Depends on the two solvers' block_owner arrays
  !> having already been populated by partition_blocks().
  subroutine build_coupling_schedule(FUSS_domain, MOSE_domain, level)
    use MOSE_Global_m, only: nsc
    use hydra_Mod_Timers, only: timer_set_interface_counts
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    integer, intent(in) :: level
    ! Local
    integer :: i, Bm, Bs, fuss_o, mose_o
    integer :: n_F_recv, n_F_send, n_M_recv, n_M_send
    integer :: n_iface_owned
    type(level_sched_t), pointer :: L

    if (.not. allocated(levels)) allocate(levels(max(level,1)))
    if (level > size(levels)) then
      block
        type(level_sched_t), allocatable :: tmp(:)
        integer :: n_old, k
        n_old = size(levels)
        allocate(tmp(level))
        do k = 1, n_old
          tmp(k) = levels(k)
        end do
        call move_alloc(tmp, levels)
      end block
    end if
    L => levels(level)
    if (L%built) return

    call reset_level(L)

    ! Partner index always useful (even in serial); allocate sized to bc arrays.
    allocate(L%partner_of_FUSS(FUSS_domain%nbound)); L%partner_of_FUSS = 0
    allocate(L%partner_of_MOSE(MOSE_domain%nbound)); L%partner_of_MOSE = 0
    call build_partner_indices(FUSS_domain, MOSE_domain, L)

    ! Wall fluid-conductivity store (needed in serial too). Starts unset: until the
    ! fluid side has produced a value each routine uses its own local estimate.
    allocate(L%k_fluid_wall_MOSEbc(MOSE_domain%nbound)); L%k_fluid_wall_MOSEbc = K_WALL_UNSET
    allocate(L%k_fluid_wall_FUSSbc(FUSS_domain%nbound)); L%k_fluid_wall_FUSSbc = K_WALL_UNSET

    ! Partner halves of the interface balance (needed in serial too)
    allocate(L%half_FUSSbc(NHALF103, max(FUSS_domain%nbound,1))); L%half_FUSSbc = 0.0d0
    allocate(L%half_MOSEbc(NHALF103, max(MOSE_domain%nbound,1))); L%half_MOSEbc = 0.0d0

    ! Built before the serial/single-rank early returns below: the coupling loops
    ! iterate these lists in every build, MPI or not.
    call build_own103_lists(FUSS_domain, MOSE_domain, L)

#ifndef USE_MPI
    call timer_set_interface_counts(0, count_owned_interface(FUSS_domain))
    L%built = .true.
    return
#else
    if (mpi_size_ <= 1) then
      call timer_set_interface_counts(0, count_owned_interface(FUSS_domain))
      L%built = .true.
      return
    end if

    ! --- PASS 1: count entries per direction ---
    n_F_recv = 0; n_F_send = 0
    do i = 1, FUSS_domain%nbound
      if (.not. is_coupled_FUSS(FUSS_domain%bc(i)%type)) cycle
      Bm = FUSS_domain%bc(i)%b
      Bs = FUSS_domain%bc(i)%bs
      fuss_o = FUSS_block_owner(Bm)
      mose_o = MOSE_block_owner(Bs)
      if (fuss_o == mose_o) cycle  ! local-local: no MPI
      if (mpi_rank_ == fuss_o) n_F_recv = n_F_recv + 1
      if (mpi_rank_ == mose_o) n_F_send = n_F_send + 1
    end do

    n_M_recv = 0; n_M_send = 0
    do i = 1, MOSE_domain%nbound
      if (MOSE_domain%bc(i)%type /= 103) cycle
      Bm = MOSE_domain%bc(i)%b
      Bs = MOSE_domain%bc(i)%bs
      mose_o = MOSE_block_owner(Bm)
      fuss_o = FUSS_block_owner(Bs)
      if (mose_o == fuss_o) cycle
      if (mpi_rank_ == mose_o) n_M_recv = n_M_recv + 1
      if (mpi_rank_ == fuss_o) n_M_send = n_M_send + 1
    end do

    n_iface_owned = count_owned_interface(FUSS_domain)
    call timer_set_interface_counts(n_F_recv, n_iface_owned)

    L%F_recv%n_entries = n_F_recv
    L%F_send%n_entries = n_F_send
    L%M_recv%n_entries = n_M_recv
    L%M_send%n_entries = n_M_send

    L%F_recv%payload_per_entry = gc_ + NHALF103 + nsc
    L%F_send%payload_per_entry = gc_ + NHALF103 + nsc
    L%M_recv%payload_per_entry = gc_ + NHALF103 + 1
    L%M_send%payload_per_entry = gc_ + NHALF103 + 1

    allocate(L%F_recv_ent(max(n_F_recv,1)))
    allocate(L%F_send_ent(max(n_F_send,1)))
    allocate(L%M_recv_ent(max(n_M_recv,1)))
    allocate(L%M_send_ent(max(n_M_send,1)))

    ! --- PASS 2: fill entries ---
    call fill_FUSS_entries(FUSS_domain, L)
    call fill_MOSE_entries(MOSE_domain, L)

    ! Sort each list by remote_rank and build rank-groups
    call sort_recv_by_rank(L%F_recv_ent, n_F_recv)
    call sort_recv_by_rank(L%M_recv_ent, n_M_recv)
    call sort_send_by_rank(L%F_send_ent, n_F_send)
    call sort_send_by_rank(L%M_send_ent, n_M_send)
    call build_groups_recv(L%F_recv_ent, n_F_recv, L%F_recv)
    call build_groups_recv(L%M_recv_ent, n_M_recv, L%M_recv)
    call build_groups_send(L%F_send_ent, n_F_send, L%F_send)
    call build_groups_send(L%M_send_ent, n_M_send, L%M_send)

    ! Allocate per-direction buffers and request arrays
    call alloc_dir_buf(L%F_recv)
    call alloc_dir_buf(L%F_send)
    call alloc_dir_buf(L%M_recv)
    call alloc_dir_buf(L%M_send)

    ! Per-BC remote storage for the wall-T routines
    if (n_F_recv > 0) then
      allocate(L%F_remote_P(nsc, FUSS_domain%nbound)); L%F_remote_P = 0.0d0
    end if
    if (n_M_recv > 0) then
      allocate(L%M_remote_matID(MOSE_domain%nbound)); L%M_remote_matID = 0.0d0
    end if

    ! Reverse-flux schedules mirror the forward pairings, but the direction is
    ! swapped: forward FUSS_recv becomes backward FUSS->MOSE send, etc.
    call build_reverse_flux_schedule(FUSS_domain, MOSE_domain, L)

    if (any(FUSS_domain%bc(1:FUSS_domain%nbound)%type == 307)) call build_ablation_schedule(L)

    L%built = .true.
#endif
  end subroutine build_coupling_schedule


  !---------------------------------------------------------------------------
  subroutine cleanup_coupling_schedule()
    implicit none
    integer :: k
    if (.not. allocated(levels)) return
    do k = 1, size(levels)
      call reset_level(levels(k))
    end do
    deallocate(levels)
  end subroutine cleanup_coupling_schedule


  !---------------------------------------------------------------------------
  !> Build partner_of_* arrays (purely local/serial bookkeeping).
  !> partner_of_FUSS(i) points to the MOSE bc index j whose (Bm_M,Im_M,Jm_M,Km_M,Fm_M)
  !> equals FUSS's (Bs,Is,Js,Ks,Fs).
  subroutine build_partner_indices(FUSS_domain, MOSE_domain, L)
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(level_sched_t), intent(inout) :: L
    integer :: i, j
    do i = 1, FUSS_domain%nbound
      if (.not. is_coupled_FUSS(FUSS_domain%bc(i)%type)) cycle
      do j = 1, MOSE_domain%nbound
        if (MOSE_domain%bc(j)%type /= 103) cycle
        if (FUSS_domain%bc(i)%bs == MOSE_domain%bc(j)%b  .and. &
            FUSS_domain%bc(i)%is == MOSE_domain%bc(j)%i  .and. &
            FUSS_domain%bc(i)%js == MOSE_domain%bc(j)%j  .and. &
            FUSS_domain%bc(i)%ks == MOSE_domain%bc(j)%k  .and. &
            FUSS_domain%bc(i)%fs == MOSE_domain%bc(j)%f) then
          L%partner_of_FUSS(i) = j
          L%partner_of_MOSE(j) = i
          exit
        end if
      end do
    end do
  end subroutine build_partner_indices


#ifdef USE_MPI
  !---------------------------------------------------------------------------
  subroutine fill_FUSS_entries(FUSS_domain, L)
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    type(level_sched_t), intent(inout) :: L
    integer :: i, Bm, Bs, fuss_o, mose_o
    integer :: nr, ns
    nr = 0; ns = 0
    do i = 1, FUSS_domain%nbound
      if (.not. is_coupled_FUSS(FUSS_domain%bc(i)%type)) cycle
      Bm = FUSS_domain%bc(i)%b
      Bs = FUSS_domain%bc(i)%bs
      fuss_o = FUSS_block_owner(Bm)
      mose_o = MOSE_block_owner(Bs)
      if (fuss_o == mose_o) cycle
      if (mpi_rank_ == fuss_o) then
        nr = nr + 1
        L%F_recv_ent(nr)%bc_idx      = i
        L%F_recv_ent(nr)%remote_rank = mose_o
        L%F_recv_ent(nr)%remote_bs   = Bs
      end if
      if (mpi_rank_ == mose_o) then
        ns = ns + 1
        L%F_send_ent(ns)%global_bc_idx = i
        L%F_send_ent(ns)%remote_rank   = fuss_o
        L%F_send_ent(ns)%local_bs      = Bs
        L%F_send_ent(ns)%is  = FUSS_domain%bc(i)%is
        L%F_send_ent(ns)%js  = FUSS_domain%bc(i)%js
        L%F_send_ent(ns)%ks  = FUSS_domain%bc(i)%ks
        L%F_send_ent(ns)%fs  = FUSS_domain%bc(i)%fs
        L%F_send_ent(ns)%d11 = FUSS_domain%bc(i)%d11
        L%F_send_ent(ns)%d12 = FUSS_domain%bc(i)%d12
        L%F_send_ent(ns)%d21 = FUSS_domain%bc(i)%d21
        L%F_send_ent(ns)%d22 = FUSS_domain%bc(i)%d22
      end if
    end do
  end subroutine fill_FUSS_entries


  !---------------------------------------------------------------------------
  subroutine fill_MOSE_entries(MOSE_domain, L)
    implicit none
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(level_sched_t), intent(inout) :: L
    integer :: i, Bm, Bs, fuss_o, mose_o
    integer :: nr, ns
    nr = 0; ns = 0
    do i = 1, MOSE_domain%nbound
      if (MOSE_domain%bc(i)%type /= 103) cycle
      Bm = MOSE_domain%bc(i)%b
      Bs = MOSE_domain%bc(i)%bs
      mose_o = MOSE_block_owner(Bm)
      fuss_o = FUSS_block_owner(Bs)
      if (mose_o == fuss_o) cycle
      if (mpi_rank_ == mose_o) then
        nr = nr + 1
        L%M_recv_ent(nr)%bc_idx      = i
        L%M_recv_ent(nr)%remote_rank = fuss_o
        L%M_recv_ent(nr)%remote_bs   = Bs
      end if
      if (mpi_rank_ == fuss_o) then
        ns = ns + 1
        L%M_send_ent(ns)%global_bc_idx = i
        L%M_send_ent(ns)%remote_rank   = mose_o
        L%M_send_ent(ns)%local_bs      = Bs
        L%M_send_ent(ns)%is  = MOSE_domain%bc(i)%is
        L%M_send_ent(ns)%js  = MOSE_domain%bc(i)%js
        L%M_send_ent(ns)%ks  = MOSE_domain%bc(i)%ks
        L%M_send_ent(ns)%fs  = MOSE_domain%bc(i)%fs
        L%M_send_ent(ns)%d11 = MOSE_domain%bc(i)%d11
        L%M_send_ent(ns)%d12 = MOSE_domain%bc(i)%d12
        L%M_send_ent(ns)%d21 = MOSE_domain%bc(i)%d21
        L%M_send_ent(ns)%d22 = MOSE_domain%bc(i)%d22
      end if
    end do
  end subroutine fill_MOSE_entries


  !---------------------------------------------------------------------------
  !> Reverse-flux schedule: pairs entries by global_bc_idx matching forward dirs.
  !> FUSS forward recv -> reverse send from FUSS to MOSE; uses same rank pairs.
  subroutine build_reverse_flux_schedule(FUSS_domain, MOSE_domain, L)
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    type(level_sched_t), intent(inout) :: L
    integer :: i, j, n, k
    integer :: Bm, Bs, fuss_o, mose_o
    integer :: nrf_s, nrf_r, nrm_s, nrm_r

    ! FUSS-primary: forward Tg flowed MOSE->FUSS. Reverse flux flows FUSS->MOSE
    ! and is applied into MOSE bc(partner)%ext_flux(np).
    nrf_s = L%F_recv%n_entries           ! FUSS owner sends reverse flux
    nrf_r = L%F_send%n_entries           ! MOSE owner receives reverse flux
    L%RF_FUSS_send%n_entries = nrf_s
    L%RF_FUSS_send%payload_per_entry = 1
    L%RF_FUSS_recv%n_entries = nrf_r
    L%RF_FUSS_recv%payload_per_entry = 1
    ! The groups mirror the forward direction's rank-group layout (entries already sorted).
    call copy_groups(L%F_recv, L%RF_FUSS_send)
    call copy_groups(L%F_send, L%RF_FUSS_recv)
    call alloc_dir_buf(L%RF_FUSS_send)
    call alloc_dir_buf(L%RF_FUSS_recv)

    ! Map RF_FUSS_recv slot -> local MOSE bc idx (partner of the global FUSS bc idx)
    allocate(L%RF_FUSS_recv_mosebc(max(nrf_r,1)))
    L%RF_FUSS_recv_mosebc = 0
    do k = 1, nrf_r
      i = L%F_send_ent(k)%global_bc_idx
      ! partner: the MOSE bc whose (b,i,j,k,f) matches (bs,is,js,ks,fs) of FUSS bc i
      do j = 1, MOSE_domain%nbound
        if (MOSE_domain%bc(j)%type /= 103) cycle
        if (FUSS_domain%bc(i)%bs == MOSE_domain%bc(j)%b  .and. &
            FUSS_domain%bc(i)%is == MOSE_domain%bc(j)%i  .and. &
            FUSS_domain%bc(i)%js == MOSE_domain%bc(j)%j  .and. &
            FUSS_domain%bc(i)%ks == MOSE_domain%bc(j)%k  .and. &
            FUSS_domain%bc(i)%fs == MOSE_domain%bc(j)%f) then
          L%RF_FUSS_recv_mosebc(k) = j
          exit
        end if
      end do
    end do

    ! MOSE-primary: forward Pg flowed FUSS->MOSE. Reverse flux flows MOSE->FUSS.
    nrm_s = L%M_recv%n_entries
    nrm_r = L%M_send%n_entries
    L%RF_MOSE_send%n_entries = nrm_s
    L%RF_MOSE_send%payload_per_entry = 1
    L%RF_MOSE_recv%n_entries = nrm_r
    L%RF_MOSE_recv%payload_per_entry = 1
    call copy_groups(L%M_recv, L%RF_MOSE_send)
    call copy_groups(L%M_send, L%RF_MOSE_recv)
    call alloc_dir_buf(L%RF_MOSE_send)
    call alloc_dir_buf(L%RF_MOSE_recv)

    allocate(L%RF_MOSE_recv_fussbc(max(nrm_r,1)))
    L%RF_MOSE_recv_fussbc = 0
    do k = 1, nrm_r
      i = L%M_send_ent(k)%global_bc_idx
      do j = 1, FUSS_domain%nbound
        if (.not. is_coupled_FUSS(FUSS_domain%bc(j)%type)) cycle
        if (MOSE_domain%bc(i)%bs == FUSS_domain%bc(j)%b  .and. &
            MOSE_domain%bc(i)%is == FUSS_domain%bc(j)%i  .and. &
            MOSE_domain%bc(i)%js == FUSS_domain%bc(j)%j  .and. &
            MOSE_domain%bc(i)%ks == FUSS_domain%bc(j)%k  .and. &
            MOSE_domain%bc(i)%fs == FUSS_domain%bc(j)%f) then
          L%RF_MOSE_recv_fussbc(k) = j
          exit
        end if
      end do
    end do
    n = 0  ! silence unused-var warnings in some compilers
  end subroutine build_reverse_flux_schedule


  !---------------------------------------------------------------------------
  !> The coupled ablating wall's two directions (exchange_ablation_M2F/_F2M): the
  !> forward pairing reused, NAB_M2F reals per entry MOSE -> FUSS, NAB_F2M FUSS -> MOSE.
  subroutine build_ablation_schedule(L)
    implicit none
    type(level_sched_t), intent(inout) :: L

    L%AB_M2F_send%n_entries = L%F_send%n_entries
    L%AB_M2F_send%payload_per_entry = NAB_M2F
    L%AB_M2F_recv%n_entries = L%F_recv%n_entries
    L%AB_M2F_recv%payload_per_entry = NAB_M2F
    call copy_groups(L%F_send, L%AB_M2F_send)
    call copy_groups(L%F_recv, L%AB_M2F_recv)
    call alloc_dir_buf(L%AB_M2F_send)
    call alloc_dir_buf(L%AB_M2F_recv)

    L%AB_F2M_send%n_entries = L%F_recv%n_entries
    L%AB_F2M_send%payload_per_entry = NAB_F2M
    L%AB_F2M_recv%n_entries = L%F_send%n_entries
    L%AB_F2M_recv%payload_per_entry = NAB_F2M
    call copy_groups(L%F_recv, L%AB_F2M_send)
    call copy_groups(L%F_send, L%AB_F2M_recv)
    call alloc_dir_buf(L%AB_F2M_send)
    call alloc_dir_buf(L%AB_F2M_recv)
  end subroutine build_ablation_schedule
#endif


  !---------------------------------------------------------------------------
  !> Exchange Tg(1:gc_) + the half (A, Teff) of the MOSE face + P(1:nsc,Is,Js,Ks)
  !> for every FUSS-primary BC with remote Bs. MOSE-owner of Bs packs and sends;
  !> FUSS-owner of Bm receives and writes into bc(i)%Tg, L%half_FUSSbc(:, bc_idx)
  !> and L%F_remote_P(:, bc_idx).  Must be called BEFORE the local
  !> Fill_Coupled_Ghost_Cell loop, which is then guarded to skip remote entries.
  subroutine exchange_coupling_Tg_P(FUSS_domain, MOSE_domain, level)
    use MOSE_Global_m, only: nsc
    implicit none
    type(FUSS_domain_type), intent(inout) :: FUSS_domain
    type(MOSE_domain_type), intent(in)    :: MOSE_domain
    integer, intent(in) :: level
#ifdef USE_MPI
    type(level_sched_t), pointer :: L
    integer :: g, k, off, i
    integer :: payload

    if (mpi_size_ <= 1) return
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    L => levels(level)
    if (.not. L%built) return
    payload = L%F_send%payload_per_entry
    if (L%F_recv%n_entries == 0 .and. L%F_send%n_entries == 0) return

    ! Post all receives first
    call post_recvs(L%F_recv, TAG_TG_P)

    ! Pack send buffer: loop over local F_send entries, compute Tg and the half of
    ! the balance from the MOSE block, append P(1:nsc, Is,Js,Ks).
    do k = 1, L%F_send%n_entries
      associate (e => L%F_send_ent(k))
        call pack_Tg_P_entry(MOSE_domain%blk(e%local_bs), &
                             e%is, e%js, e%ks, e%fs, &
                             L%F_send%buf((k-1)*payload + 1 : k*payload))
      end associate
    end do

    call post_sends(L%F_send, TAG_TG_P)
    call wait_all(L%F_recv)

    ! Unpack recv buffer into FUSS bc(i)%Tg, L%half_FUSSbc and L%F_remote_P
    payload = L%F_recv%payload_per_entry
    do k = 1, L%F_recv%n_entries
      i = L%F_recv_ent(k)%bc_idx
      off = (k-1)*payload
      do g = 1, gc_
        FUSS_domain%bcv(FUSS_domain%bc(i)%val)%Tg(g) = L%F_recv%buf(off + g)
      end do
      L%half_FUSSbc(:, i)   = L%F_recv%buf(off + gc_ + 1 : off + gc_ + NHALF103)
      L%F_remote_P(1:nsc, i) = L%F_recv%buf(off + gc_ + NHALF103 + 1 : off + gc_ + NHALF103 + nsc)
    end do

    call wait_all(L%F_send)
#endif
  end subroutine exchange_coupling_Tg_P


#ifdef USE_MPI
  !---------------------------------------------------------------------------
  !> Pack one F_send entry: [Tg(1..gc_), A, Teff, P(1:nsc, Is,Js,Ks)].
  !> Tg as Ghost_Coupling_FUSS; (A, Teff) of face Fs of the MOSE cell (Is,Js,Ks) as
  !> Fill_Coupled_Ghost_Cell computes them for a local partner (local-only access).
  subroutine pack_Tg_P_entry(blks, Is, Js, Ks, Fs, buf_out)
    use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot, EOS
    use MOSE_Global_m, only: nsc, np
    use hydra_Parameters_m, only: guide_
    use hydra_Global_m, only: gc_
    use MOSE_Advanced_Types_m, only: MOSE_block_type
    use hydraMF_Lib_Metrics, only: MOSE_Wall_Half
    implicit none
    type(MOSE_block_type), intent(in) :: blks
    integer, intent(in)  :: Is, Js, Ks, Fs
    real(R8), intent(out) :: buf_out(:)
    ! Local
    integer :: g, Is_, Js_, Ks_
    real(R8) :: rho, Rgas

    ! Normal-direction ghost cells (indices 1..gc_ of Tg)
    do g = 1, gc_
      Is_ = Is + guide_(Fs,1)*(g-1)
      Js_ = Js + guide_(Fs,2)*(g-1)
      Ks_ = Ks + guide_(Fs,3)*(g-1)
      call co_rotot_Rtot ( blks%P(1:nsc,Is_,Js_,Ks_), rho, Rgas )
      buf_out(g) = EOS ( p=blks%P(np,Is_,Js_,Ks_), rho=rho, R=Rgas )
    end do

    ! Half of the interface balance of the MOSE face
    call MOSE_Wall_Half ( blks, Is, Js, Ks, Fs, buf_out(gc_+1), buf_out(gc_+2) )

    ! Trailing nsc reals: the species densities at the BC interior cell (Is,Js,Ks)
    buf_out(gc_+NHALF103+1 : gc_+NHALF103+nsc) = blks%P(1:nsc, Is, Js, Ks)
  end subroutine pack_Tg_P_entry
#endif


  !---------------------------------------------------------------------------
  !> Exchange Pg(1,1..gc_) + the half (A, Teff) of the FUSS face + matID(Is,Js,Ks)
  !> for every MOSE-primary BC with remote Bs.
  subroutine exchange_coupling_Pg_matID(FUSS_domain, MOSE_domain, level)
    implicit none
    type(FUSS_domain_type), intent(in)    :: FUSS_domain
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
    integer, intent(in) :: level
#ifdef USE_MPI
    type(level_sched_t), pointer :: L
    integer :: g, k, i, off, payload

    if (mpi_size_ <= 1) return
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    L => levels(level)
    if (.not. L%built) return
    if (L%M_recv%n_entries == 0 .and. L%M_send%n_entries == 0) return

    call post_recvs(L%M_recv, TAG_PG_MID)

    payload = L%M_send%payload_per_entry
    do k = 1, L%M_send%n_entries
      associate (e => L%M_send_ent(k))
        call pack_Pg_matID_entry(FUSS_domain%blk(e%local_bs), &
                                 e%is, e%js, e%ks, e%fs, &
                                 L%M_send%buf((k-1)*payload + 1 : k*payload))
      end associate
    end do

    call post_sends(L%M_send, TAG_PG_MID)
    call wait_all(L%M_recv)

    payload = L%M_recv%payload_per_entry
    do k = 1, L%M_recv%n_entries
      i = L%M_recv_ent(k)%bc_idx
      off = (k-1)*payload
      do g = 1, gc_
        MOSE_domain%bc(i)%Pg(1,g) = L%M_recv%buf(off + g)
      end do
      L%half_MOSEbc(:, i) = L%M_recv%buf(off + gc_ + 1 : off + gc_ + NHALF103)
      L%M_remote_matID(i) = L%M_recv%buf(off + gc_ + NHALF103 + 1)
    end do

    call wait_all(L%M_send)
#endif
  end subroutine exchange_coupling_Pg_matID


#ifdef USE_MPI
  !---------------------------------------------------------------------------
  !> Pack one M_send entry: [Pg(1,1..gc_), A, Teff, matID(Is,Js,Ks)], the FUSS
  !> counterpart of pack_Tg_P_entry.
  subroutine pack_Pg_matID_entry(blks, Is, Js, Ks, Fs, buf_out)
    use hydra_Parameters_m, only: guide_
    use hydra_Global_m, only: gc_
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use hydraMF_Lib_Metrics, only: FUSS_Wall_Half
    implicit none
    type(FUSS_block_type), intent(in) :: blks
    integer, intent(in) :: Is, Js, Ks, Fs
    real(R8), intent(out) :: buf_out(:)
    ! Local
    integer :: g, Is_, Js_, Ks_

    do g = 1, gc_
      Is_ = Is + guide_(Fs,1)*(g-1)
      Js_ = Js + guide_(Fs,2)*(g-1)
      Ks_ = Ks + guide_(Fs,3)*(g-1)
      buf_out(g) = blks%T(Is_,Js_,Ks_)
    end do

    ! Half of the interface balance of the FUSS face
    call FUSS_Wall_Half ( blks, Is, Js, Ks, Fs, buf_out(gc_+1), buf_out(gc_+2) )

    buf_out(gc_+NHALF103+1) = blks%matID(Is,Js,Ks)
  end subroutine pack_Pg_matID_entry
#endif


  !---------------------------------------------------------------------------
  !> Store / read the half (A, Teff) of the interface balance of the partner face of
  !> FUSS bc i (the MOSE face) and of MOSE bc i (the FUSS face). The setters are called
  !> from OpenMP loops in which every entry is written by one thread only. A missing
  !> entry reads as A = 0: the partner then drops out of Tint (one-sided wall).
  subroutine set_partner_half_FUSS(level, i, A, Teff)
    implicit none
    integer,  intent(in) :: level, i
    real(R8), intent(in) :: A, Teff
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    if (.not. allocated(levels(level)%half_FUSSbc)) return
    if (i < 1 .or. i > size(levels(level)%half_FUSSbc, 2)) return
    levels(level)%half_FUSSbc(1, i) = A
    levels(level)%half_FUSSbc(2, i) = Teff
  end subroutine set_partner_half_FUSS

  subroutine set_partner_half_MOSE(level, i, A, Teff)
    implicit none
    integer,  intent(in) :: level, i
    real(R8), intent(in) :: A, Teff
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    if (.not. allocated(levels(level)%half_MOSEbc)) return
    if (i < 1 .or. i > size(levels(level)%half_MOSEbc, 2)) return
    levels(level)%half_MOSEbc(1, i) = A
    levels(level)%half_MOSEbc(2, i) = Teff
  end subroutine set_partner_half_MOSE

  pure subroutine get_partner_half_FUSS(level, i, A, Teff)
    implicit none
    integer,  intent(in)  :: level, i
    real(R8), intent(out) :: A, Teff
    A = 0.0d0
    Teff = 0.0d0
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    if (.not. allocated(levels(level)%half_FUSSbc)) return
    if (i < 1 .or. i > size(levels(level)%half_FUSSbc, 2)) return
    A    = levels(level)%half_FUSSbc(1, i)
    Teff = levels(level)%half_FUSSbc(2, i)
  end subroutine get_partner_half_FUSS

  pure subroutine get_partner_half_MOSE(level, i, A, Teff)
    implicit none
    integer,  intent(in)  :: level, i
    real(R8), intent(out) :: A, Teff
    A = 0.0d0
    Teff = 0.0d0
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    if (.not. allocated(levels(level)%half_MOSEbc)) return
    if (i < 1 .or. i > size(levels(level)%half_MOSEbc, 2)) return
    A    = levels(level)%half_MOSEbc(1, i)
    Teff = levels(level)%half_MOSEbc(2, i)
  end subroutine get_partner_half_MOSE


  !---------------------------------------------------------------------------
  !> Store the wall fluid conductivity (k_l + k_t) computed by the MOSE-side wall
  !> routine for MOSE bc entry i. Called from inside the OpenMP loop of
  !> Compute_MOSE_Flux: every entry is written by exactly one thread, so no
  !> synchronisation is needed.
  subroutine set_k_wall_MOSE(level, i, k_wall)
    implicit none
    integer,  intent(in) :: level, i
    real(R8), intent(in) :: k_wall
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    if (.not. allocated(levels(level)%k_fluid_wall_MOSEbc)) return
    if (i < 1 .or. i > size(levels(level)%k_fluid_wall_MOSEbc)) return
    levels(level)%k_fluid_wall_MOSEbc(i) = k_wall
  end subroutine set_k_wall_MOSE


  !---------------------------------------------------------------------------
  !> Wall fluid conductivity for an MOSE bc entry (K_WALL_UNSET when unavailable).
  pure function get_k_wall_MOSE(level, i) result(k_wall)
    integer, intent(in) :: level, i
    real(R8) :: k_wall
    k_wall = K_WALL_UNSET
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    if (.not. allocated(levels(level)%k_fluid_wall_MOSEbc)) return
    if (i < 1 .or. i > size(levels(level)%k_fluid_wall_MOSEbc)) return
    k_wall = levels(level)%k_fluid_wall_MOSEbc(i)
  end function get_k_wall_MOSE


  !---------------------------------------------------------------------------
  !> Same quantity seen from the FUSS bc index space (filled by sync_k_fluid_wall).
  pure function get_k_wall_FUSS(level, i) result(k_wall)
    integer, intent(in) :: level, i
    real(R8) :: k_wall
    k_wall = K_WALL_UNSET
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    if (.not. allocated(levels(level)%k_fluid_wall_FUSSbc)) return
    if (i < 1 .or. i > size(levels(level)%k_fluid_wall_FUSSbc)) return
    k_wall = levels(level)%k_fluid_wall_FUSSbc(i)
  end function get_k_wall_FUSS


  !---------------------------------------------------------------------------
  !> Mirror k_fluid_wall_MOSEbc onto the partner FUSS entries, so that the
  !> solid-side wall routine builds its interface temperature with the very same
  !> fluid conductivity the fluid side uses in Tint and in its own heat flux.
  !> Local partners are copied directly; remote ones travel on the same rank
  !> pairing as the MOSE->FUSS reverse flux.
  subroutine sync_k_fluid_wall(FUSS_domain, MOSE_domain, level)
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    integer, intent(in) :: level
    type(level_sched_t), pointer :: L
    integer :: i, j
#ifdef USE_MPI
    integer :: k
#endif

    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    L => levels(level)
    if (.not. allocated(L%k_fluid_wall_MOSEbc) .or. .not. allocated(L%k_fluid_wall_FUSSbc)) return

    ! Local-local pairs: straight copy through the partner map.
    do i = 1, MOSE_domain%nbound
      if (MOSE_domain%bc(i)%type /= 103) cycle
#ifdef USE_MPI
      if (allocated(MOSE_block_owner)) then
        if (MOSE_block_owner(MOSE_domain%bc(i)%b) /= mpi_rank_) cycle
      end if
#endif
      j = L%partner_of_MOSE(i)
      if (j < 1) cycle
#ifdef USE_MPI
      if (allocated(FUSS_block_owner)) then
        if (FUSS_block_owner(FUSS_domain%bc(j)%b) /= mpi_rank_) cycle
      end if
#endif
      L%k_fluid_wall_FUSSbc(j) = L%k_fluid_wall_MOSEbc(i)
    end do

#ifdef USE_MPI
    if (mpi_size_ <= 1) return
    if (.not. L%built) return
    if (L%RF_MOSE_send%n_entries == 0 .and. L%RF_MOSE_recv%n_entries == 0) return

    call post_recvs(L%RF_MOSE_recv, TAG_K_FLUID)

    do k = 1, L%RF_MOSE_send%n_entries
      i = L%M_recv_ent(k)%bc_idx
      L%RF_MOSE_send%buf(k) = L%k_fluid_wall_MOSEbc(i)
    end do

    call post_sends(L%RF_MOSE_send, TAG_K_FLUID)
    call wait_all(L%RF_MOSE_recv)

    do k = 1, L%RF_MOSE_recv%n_entries
      j = L%RF_MOSE_recv_fussbc(k)
      if (j > 0) L%k_fluid_wall_FUSSbc(j) = L%RF_MOSE_recv%buf(k)
    end do

    call wait_all(L%RF_MOSE_send)
#endif
  end subroutine sync_k_fluid_wall


  !---------------------------------------------------------------------------
  !> After Compute_FUSS_Flux has written FUSS%bc(i)%ext_flux = 0.5*FUSS_new_flux
  !> for each FUSS type(103) entry, this routine packs the FUSS_new_flux value
  !> for each ENTRY WITH REMOTE Bs and sends it to the MOSE-owner, which
  !> subtracts 0.5*FUSS_new_flux from partner MOSE%bc(j)%ext_flux(np).
  !> Expects the caller to provide the per-entry FUSS_new_flux in a temp array
  !> matching FUSS%bc index space.
  subroutine exchange_coupling_reverse_flux_FUSS(FUSS_new_flux_arr, FUSS_domain, MOSE_domain, level)
    use MOSE_Global_m, only: nprim, np
    implicit none
    real(R8), intent(in) :: FUSS_new_flux_arr(:)   !< (FUSS%nbound), 0 where unused
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
    integer, intent(in) :: level
#ifdef USE_MPI
    type(level_sched_t), pointer :: L
    integer :: k, i, j

    if (mpi_size_ <= 1) return
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    L => levels(level)
    if (.not. L%built) return
    if (L%RF_FUSS_send%n_entries == 0 .and. L%RF_FUSS_recv%n_entries == 0) return

    call post_recvs(L%RF_FUSS_recv, TAG_RFLUX_F)

    ! Pack: L%RF_FUSS_send is grouped identically to L%F_recv; entry k maps to
    ! L%F_recv_ent(k)%bc_idx which is the local FUSS bc index.
    do k = 1, L%RF_FUSS_send%n_entries
      i = L%F_recv_ent(k)%bc_idx
      L%RF_FUSS_send%buf(k) = FUSS_new_flux_arr(i)
    end do

    call post_sends(L%RF_FUSS_send, TAG_RFLUX_F)
    call wait_all(L%RF_FUSS_recv)

    ! Apply: for each recv slot, locate partner MOSE bc and subtract 0.5*flux from ext_flux(np).
    do k = 1, L%RF_FUSS_recv%n_entries
      j = L%RF_FUSS_recv_mosebc(k)
      if (j > 0) then
        MOSE_domain%bc(j)%ext_flux(np) = MOSE_domain%bc(j)%ext_flux(np) &
                                       - 0.5d0 * L%RF_FUSS_recv%buf(k)
      end if
    end do

    call wait_all(L%RF_FUSS_send)
#endif
    ! Dummy usage silences unused-arg warnings under some compilers
    if (.false.) then
      if (size(FUSS_new_flux_arr) < 0) return
      if (FUSS_domain%nbound < 0) return
      if (MOSE_domain%nbound < 0) return
    end if
  end subroutine exchange_coupling_reverse_flux_FUSS


  !---------------------------------------------------------------------------
  subroutine exchange_coupling_reverse_flux_MOSE(MOSE_new_flux_np_arr, FUSS_domain, MOSE_domain, level)
    implicit none
    real(R8), intent(in) :: MOSE_new_flux_np_arr(:)  !< (MOSE%nbound), 0 where unused
    type(FUSS_domain_type), intent(inout) :: FUSS_domain
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    integer, intent(in) :: level
#ifdef USE_MPI
    type(level_sched_t), pointer :: L
    integer :: k, i, j

    if (mpi_size_ <= 1) return
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    L => levels(level)
    if (.not. L%built) return
    if (L%RF_MOSE_send%n_entries == 0 .and. L%RF_MOSE_recv%n_entries == 0) return

    call post_recvs(L%RF_MOSE_recv, TAG_RFLUX_M)

    do k = 1, L%RF_MOSE_send%n_entries
      i = L%M_recv_ent(k)%bc_idx
      L%RF_MOSE_send%buf(k) = MOSE_new_flux_np_arr(i)
    end do

    call post_sends(L%RF_MOSE_send, TAG_RFLUX_M)
    call wait_all(L%RF_MOSE_recv)

    do k = 1, L%RF_MOSE_recv%n_entries
      j = L%RF_MOSE_recv_fussbc(k)
      if (j > 0) then
        FUSS_domain%bcv(FUSS_domain%bc(j)%val)%ext_flux = FUSS_domain%bcv(FUSS_domain%bc(j)%val)%ext_flux &
                                   - 0.5d0 * L%RF_MOSE_recv%buf(k)
      end if
    end do

    call wait_all(L%RF_MOSE_send)
#endif
    if (.false.) then
      if (size(MOSE_new_flux_np_arr) < 0) return
      if (FUSS_domain%nbound < 0) return
      if (MOSE_domain%nbound < 0) return
    end if
  end subroutine exchange_coupling_reverse_flux_MOSE


  !---------------------------------------------------------------------------
  !> The coupled ablating wall, MOSE -> FUSS: vals(:, i) of a FUSS 307 face i, filled
  !> by the rank that owns its MOSE partner's block, is copied to the rank that owns
  !> the face's FUSS block. A face whose two blocks share a rank needs nothing: the
  !> caller has filled its column already. No-op in serial and on one rank.
  subroutine exchange_ablation_M2F(vals, level)
    implicit none
    real(R8), intent(inout) :: vals(:,:)   !< (NAB_M2F, FUSS%nbound)
    integer, intent(in) :: level
#ifdef USE_MPI
    type(level_sched_t), pointer :: L
    integer :: k, i

    if (mpi_size_ <= 1) return
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    L => levels(level)
    if (.not. L%built) return
    if (L%AB_M2F_send%n_entries == 0 .and. L%AB_M2F_recv%n_entries == 0) return

    call post_recvs(L%AB_M2F_recv, TAG_AB_M2F)
    ! Slot k of the send side is F_send's entry k: the FUSS bc index it serves
    do k = 1, L%AB_M2F_send%n_entries
      i = L%F_send_ent(k)%global_bc_idx
      L%AB_M2F_send%buf((k-1)*NAB_M2F + 1 : k*NAB_M2F) = vals(1:NAB_M2F, i)
    end do
    call post_sends(L%AB_M2F_send, TAG_AB_M2F)
    call wait_all(L%AB_M2F_recv)
    do k = 1, L%AB_M2F_recv%n_entries
      i = L%F_recv_ent(k)%bc_idx
      vals(1:NAB_M2F, i) = L%AB_M2F_recv%buf((k-1)*NAB_M2F + 1 : k*NAB_M2F)
    end do
    call wait_all(L%AB_M2F_send)
#endif
    if (.false.) then
      if (size(vals) < 0) return
      if (level < 0) return
    end if
  end subroutine exchange_ablation_M2F


  !---------------------------------------------------------------------------
  !> The coupled ablating wall, FUSS -> MOSE: vals(:, i) of a FUSS 307 face i, filled
  !> by the rank that owns the face's FUSS block, is copied to the rank that owns its
  !> MOSE partner's block (the reverse of exchange_ablation_M2F).
  subroutine exchange_ablation_F2M(vals, level)
    implicit none
    real(R8), intent(inout) :: vals(:,:)   !< (NAB_F2M, FUSS%nbound)
    integer, intent(in) :: level
#ifdef USE_MPI
    type(level_sched_t), pointer :: L
    integer :: k, i

    if (mpi_size_ <= 1) return
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    L => levels(level)
    if (.not. L%built) return
    if (L%AB_F2M_send%n_entries == 0 .and. L%AB_F2M_recv%n_entries == 0) return

    call post_recvs(L%AB_F2M_recv, TAG_AB_F2M)
    ! Slot k of the send side is F_recv's entry k: the FUSS bc index this rank owns
    do k = 1, L%AB_F2M_send%n_entries
      i = L%F_recv_ent(k)%bc_idx
      L%AB_F2M_send%buf((k-1)*NAB_F2M + 1 : k*NAB_F2M) = vals(1:NAB_F2M, i)
    end do
    call post_sends(L%AB_F2M_send, TAG_AB_F2M)
    call wait_all(L%AB_F2M_recv)
    do k = 1, L%AB_F2M_recv%n_entries
      i = L%F_send_ent(k)%global_bc_idx
      vals(1:NAB_F2M, i) = L%AB_F2M_recv%buf((k-1)*NAB_F2M + 1 : k*NAB_F2M)
    end do
    call wait_all(L%AB_F2M_send)
#endif
    if (.false.) then
      if (size(vals) < 0) return
      if (level < 0) return
    end if
  end subroutine exchange_ablation_F2M


  !---------------------------------------------------------------------------
  !> Accessors for refactored consumers
  pure function partner_of_FUSS_bc(level, i) result(j)
    integer, intent(in) :: level, i
    integer :: j
    j = 0
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    if (.not. allocated(levels(level)%partner_of_FUSS)) return
    if (i < 1 .or. i > size(levels(level)%partner_of_FUSS)) return
    j = levels(level)%partner_of_FUSS(i)
  end function partner_of_FUSS_bc

  !> FUSS faces paired with a MOSE 103 face: the conjugate wall (103) and the coupled
  !> ablating wall (307). Every FUSS-side pairing and schedule filter uses it, so
  !> a 307 face gets its partner, its lists and its exchange entries exactly as a 103 face
  !> does; the MOSE side stays 103. 104 couples through its own segments
  !> (hydraMF_Lib_Coupling_Segments) and stays out: in the 103 lists it would get a second flux.
  pure logical function is_coupled_FUSS ( bctype )
    integer, intent(in) :: bctype
    is_coupled_FUSS = ( bctype == 103 .or. bctype == 307 )
  end function is_coupled_FUSS

  pure function partner_of_MOSE_bc(level, i) result(j)
    integer, intent(in) :: level, i
    integer :: j
    j = 0
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    if (.not. allocated(levels(level)%partner_of_MOSE)) return
    if (i < 1 .or. i > size(levels(level)%partner_of_MOSE)) return
    j = levels(level)%partner_of_MOSE(i)
  end function partner_of_MOSE_bc

  !> True iff both Bm and Bs for this FUSS BC are owned locally (partner is local).
  function is_FUSS_bc_local_local(FUSS_domain, i) result(lr)
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    integer, intent(in) :: i
    logical :: lr
    integer :: Bm, Bs
#ifdef USE_MPI
    if (.not. allocated(FUSS_block_owner) .or. .not. allocated(MOSE_block_owner)) then
      lr = .true.; return
    end if
    Bm = FUSS_domain%bc(i)%b
    Bs = FUSS_domain%bc(i)%bs
    lr = (FUSS_block_owner(Bm) == mpi_rank_) .and. (MOSE_block_owner(Bs) == mpi_rank_)
#else
    lr = .true.
    if (FUSS_domain%bc(i)%b < 0) Bm = 0  ! silence unused
    if (FUSS_domain%bc(i)%bs < 0) Bs = 0
#endif
  end function is_FUSS_bc_local_local

  function is_MOSE_bc_local_local(MOSE_domain, i) result(lr)
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    integer, intent(in) :: i
    logical :: lr
    integer :: Bm, Bs
#ifdef USE_MPI
    if (.not. allocated(MOSE_block_owner) .or. .not. allocated(FUSS_block_owner)) then
      lr = .true.; return
    end if
    Bm = MOSE_domain%bc(i)%b
    Bs = MOSE_domain%bc(i)%bs
    lr = (MOSE_block_owner(Bm) == mpi_rank_) .and. (FUSS_block_owner(Bs) == mpi_rank_)
#else
    lr = .true.
    if (MOSE_domain%bc(i)%b < 0) Bm = 0
    if (MOSE_domain%bc(i)%bs < 0) Bs = 0
#endif
  end function is_MOSE_bc_local_local


  !===========================================================================
  ! Internal helpers
  !===========================================================================

  subroutine reset_level(L)
    implicit none
    type(level_sched_t), intent(inout) :: L
    if (allocated(L%F_recv_ent)) deallocate(L%F_recv_ent)
    if (allocated(L%F_send_ent)) deallocate(L%F_send_ent)
    if (allocated(L%M_recv_ent)) deallocate(L%M_recv_ent)
    if (allocated(L%M_send_ent)) deallocate(L%M_send_ent)
    if (allocated(L%F_remote_P)) deallocate(L%F_remote_P)
    if (allocated(L%M_remote_matID)) deallocate(L%M_remote_matID)
    if (allocated(L%partner_of_FUSS)) deallocate(L%partner_of_FUSS)
    if (allocated(L%partner_of_MOSE)) deallocate(L%partner_of_MOSE)
    if (allocated(L%RF_FUSS_recv_mosebc)) deallocate(L%RF_FUSS_recv_mosebc)
    if (allocated(L%RF_MOSE_recv_fussbc)) deallocate(L%RF_MOSE_recv_fussbc)
    if (allocated(L%own103_F)) deallocate(L%own103_F)
    if (allocated(L%own103_M)) deallocate(L%own103_M)
    if (allocated(L%rflux_F)) deallocate(L%rflux_F)
    if (allocated(L%rflux_M)) deallocate(L%rflux_M)
    if (allocated(L%k_fluid_wall_MOSEbc)) deallocate(L%k_fluid_wall_MOSEbc)
    if (allocated(L%k_fluid_wall_FUSSbc)) deallocate(L%k_fluid_wall_FUSSbc)
    if (allocated(L%half_FUSSbc)) deallocate(L%half_FUSSbc)
    if (allocated(L%half_MOSEbc)) deallocate(L%half_MOSEbc)
    L%n_own103_F = 0
    L%n_own103_M = 0
    call reset_dir(L%F_recv)
    call reset_dir(L%F_send)
    call reset_dir(L%M_recv)
    call reset_dir(L%M_send)
    call reset_dir(L%RF_FUSS_send)
    call reset_dir(L%RF_FUSS_recv)
    call reset_dir(L%RF_MOSE_send)
    call reset_dir(L%RF_MOSE_recv)
    call reset_dir(L%AB_M2F_send)
    call reset_dir(L%AB_M2F_recv)
    call reset_dir(L%AB_F2M_send)
    call reset_dir(L%AB_F2M_recv)
    L%built = .false.
  end subroutine reset_level

  subroutine reset_dir(d)
    implicit none
    type(dir_t), intent(inout) :: d
    if (allocated(d%groups)) deallocate(d%groups)
    if (allocated(d%buf)) deallocate(d%buf)
    if (allocated(d%reqs)) deallocate(d%reqs)
    d%n_entries = 0
    d%n_groups  = 0
    d%payload_per_entry = 0
  end subroutine reset_dir


#ifdef USE_MPI
  subroutine sort_recv_by_rank(arr, n)
    implicit none
    type(recv_entry_t), intent(inout) :: arr(:)
    integer, intent(in) :: n
    integer :: i, j
    type(recv_entry_t) :: key
    do i = 2, n
      key = arr(i)
      j = i - 1
      do while (j >= 1)
        if (arr(j)%remote_rank <= key%remote_rank) exit
        arr(j+1) = arr(j)
        j = j - 1
      end do
      arr(j+1) = key
    end do
  end subroutine sort_recv_by_rank

  subroutine sort_send_by_rank(arr, n)
    implicit none
    type(send_entry_t), intent(inout) :: arr(:)
    integer, intent(in) :: n
    integer :: i, j
    type(send_entry_t) :: key
    do i = 2, n
      key = arr(i)
      j = i - 1
      do while (j >= 1)
        if (arr(j)%remote_rank <= key%remote_rank) exit
        arr(j+1) = arr(j)
        j = j - 1
      end do
      arr(j+1) = key
    end do
  end subroutine sort_send_by_rank

  subroutine build_groups_recv(arr, n, d)
    implicit none
    type(recv_entry_t), intent(in) :: arr(:)
    integer, intent(in) :: n
    type(dir_t), intent(inout) :: d
    integer :: i, g, cur
    if (n <= 0) then
      d%n_groups = 0
      allocate(d%groups(0))
      return
    end if
    ! count
    g = 1
    do i = 2, n
      if (arr(i)%remote_rank /= arr(i-1)%remote_rank) g = g + 1
    end do
    d%n_groups = g
    allocate(d%groups(g))
    ! fill
    g = 1; cur = arr(1)%remote_rank
    d%groups(1)%rank = cur
    d%groups(1)%offset = 1
    d%groups(1)%count = 1
    do i = 2, n
      if (arr(i)%remote_rank /= cur) then
        g = g + 1
        cur = arr(i)%remote_rank
        d%groups(g)%rank = cur
        d%groups(g)%offset = i
        d%groups(g)%count = 1
      else
        d%groups(g)%count = d%groups(g)%count + 1
      end if
    end do
  end subroutine build_groups_recv

  subroutine build_groups_send(arr, n, d)
    implicit none
    type(send_entry_t), intent(in) :: arr(:)
    integer, intent(in) :: n
    type(dir_t), intent(inout) :: d
    integer :: i, g, cur
    if (n <= 0) then
      d%n_groups = 0
      allocate(d%groups(0))
      return
    end if
    g = 1
    do i = 2, n
      if (arr(i)%remote_rank /= arr(i-1)%remote_rank) g = g + 1
    end do
    d%n_groups = g
    allocate(d%groups(g))
    g = 1; cur = arr(1)%remote_rank
    d%groups(1)%rank = cur
    d%groups(1)%offset = 1
    d%groups(1)%count = 1
    do i = 2, n
      if (arr(i)%remote_rank /= cur) then
        g = g + 1
        cur = arr(i)%remote_rank
        d%groups(g)%rank = cur
        d%groups(g)%offset = i
        d%groups(g)%count = 1
      else
        d%groups(g)%count = d%groups(g)%count + 1
      end if
    end do
  end subroutine build_groups_send

  subroutine copy_groups(src, dst)
    implicit none
    type(dir_t), intent(in) :: src
    type(dir_t), intent(inout) :: dst
    integer :: g
    dst%n_groups = src%n_groups
    if (allocated(dst%groups)) deallocate(dst%groups)
    allocate(dst%groups(max(src%n_groups,0)))
    do g = 1, src%n_groups
      dst%groups(g) = src%groups(g)
    end do
  end subroutine copy_groups

  subroutine alloc_dir_buf(d)
    implicit none
    type(dir_t), intent(inout) :: d
    integer :: total
    total = max(d%n_entries * d%payload_per_entry, 1)
    if (allocated(d%buf)) deallocate(d%buf)
    allocate(d%buf(total)); d%buf = 0.0d0
    if (allocated(d%reqs)) deallocate(d%reqs)
    allocate(d%reqs(max(d%n_groups,1))); d%reqs = MPI_REQUEST_NULL
  end subroutine alloc_dir_buf

  subroutine post_recvs(d, tag)
    use hydra_Mod_Timers, only: timer_xchg_begin, timer_xchg_end
    implicit none
    type(dir_t), intent(inout) :: d
    integer, intent(in) :: tag
    integer :: g, ierr, off, cnt
    call timer_xchg_begin()
    do g = 1, d%n_groups
      off = (d%groups(g)%offset - 1) * d%payload_per_entry
      cnt = d%groups(g)%count * d%payload_per_entry
      call MPI_IRECV(d%buf(off+1), cnt, MPI_DOUBLE_PRECISION, &
                     d%groups(g)%rank, tag, MPI_COMM_WORLD, d%reqs(g), ierr)
      call check_mpi_error(ierr)
    end do
    call timer_xchg_end()
  end subroutine post_recvs

  subroutine post_sends(d, tag)
    use hydra_Mod_Timers, only: timer_xchg_begin, timer_xchg_end
    implicit none
    type(dir_t), intent(inout) :: d
    integer, intent(in) :: tag
    integer :: g, ierr, off, cnt
    call timer_xchg_begin()
    do g = 1, d%n_groups
      off = (d%groups(g)%offset - 1) * d%payload_per_entry
      cnt = d%groups(g)%count * d%payload_per_entry
      call MPI_ISEND(d%buf(off+1), cnt, MPI_DOUBLE_PRECISION, &
                     d%groups(g)%rank, tag, MPI_COMM_WORLD, d%reqs(g), ierr)
      call check_mpi_error(ierr)
    end do
    call timer_xchg_end()
  end subroutine post_sends

  subroutine wait_all(d)
    use hydra_Mod_Timers, only: timer_xchg_begin, timer_xchg_end
    implicit none
    type(dir_t), intent(inout) :: d
    integer :: ierr
    integer, allocatable :: statuses(:,:)
    if (d%n_groups <= 0) return
    call timer_xchg_begin()
    allocate(statuses(MPI_STATUS_SIZE, d%n_groups))
    call MPI_WAITALL(d%n_groups, d%reqs, statuses, ierr)
    call check_mpi_error(ierr)
    deallocate(statuses)
    call timer_xchg_end()
  end subroutine wait_all
#endif


  !---------------------------------------------------------------------------
  !> Accessors for the per-BC remote storage (used by Wall_Temperature routines
  !> when the BC's secondary block is owned by a different rank).
  function get_F_remote_P(level, i) result(ptr)
    integer, intent(in) :: level, i
    real(R8), pointer :: ptr(:)
    ptr => null()
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    if (.not. allocated(levels(level)%F_remote_P)) return
    if (i < 1 .or. i > size(levels(level)%F_remote_P, 2)) return
    ptr => levels(level)%F_remote_P(:, i)
  end function get_F_remote_P

  function get_M_remote_matID(level, i) result(v)
    integer, intent(in) :: level, i
    real(R8) :: v
    v = 0.0d0
    if (.not. allocated(levels)) return
    if (level < 1 .or. level > size(levels)) return
    if (.not. allocated(levels(level)%M_remote_matID)) return
    if (i < 1 .or. i > size(levels(level)%M_remote_matID)) return
    v = levels(level)%M_remote_matID(i)
  end function get_M_remote_matID

end module hydraMF_Mod_CouplingExchange
