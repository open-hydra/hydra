module hydraMF_IO_Wall
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use hydra_Config_Types_m, only: hydra_obj_io
  use MOSE_IO_Wall, only: MOSE_obj_io_bc => obj_io_bc
  use FUSS_IO_Wall, only: FUSS_obj_io_bc => obj_io_bc
  use MOSE_Global_m
  use FUSS_Global_m
  use Lib_ORION_data
  use FUSS_Mod_MPI, only: mpi_is_root, mpi_reduce_sum_r8_array
  implicit none
  type(ORION_data), allocatable :: IOwall(:)

contains

  subroutine Set_Wall_Columns ( FUSS_domain )
    !< The columns of the wall file. Every rank sets them: each sizes its share of the
    !< wall reduction by them (Extract_Properties_From_BC), root alone builds the file
    !< (Initialize_Wall_File). The bc records are on every rank.
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain

    hydra_obj_io%Onwall = 7
    hydra_obj_io%Owallnames = '"y+" "tauX" "tauY" "tauZ" "pw" "Tw" "qw"'
    ! A coupled ablating wall (FUSS 307) adds the gas mass flux [kg/m2/s]: what each FUSS face
    ! hands its partner (Handed_Wall) and what its MOSE partner blew. Without one the file keeps its 7 columns.
    if ( any ( FUSS_domain % bc(1:FUSS_domain % nbound) % type == 307 ) ) then
      hydra_obj_io%Onwall = 8
      hydra_obj_io%Owallnames = trim(hydra_obj_io%Owallnames)//' "mdot"'
    endif

  end subroutine Set_Wall_Columns



  subroutine Initialize_Wall_File ( FUSS_domain, MOSE_domain, extension, level )
    use MOSE_Advanced_Types_m
    use FUSS_Advanced_Types_m
    use IR_Precision
    implicit none
    type(FUSS_domain_type), intent(in) :: FUSS_domain
    type(MOSE_domain_type), intent(in) :: MOSE_domain
    character(len=*), intent(in)       :: extension
    integer, intent(in)                :: level
    ! Local
    integer :: b, f, bb, i, j, k

    IOwall%tec%extension = extension

    allocate(IOwall(level)%block(1:count(FUSS_obj_io_bc%coupling_flag)+count(MOSE_obj_io_bc%coupling_flag)))

    bb = 0
    
    do b = 1, FUSS_domain % nb; do f = 1, 6
      if (FUSS_obj_io_bc%coupling_flag( b , f )) then
        bb = bb + 1
        IOwall(level)%block(bb)%name = trim(FUSS_phase_prefix)//'B'//trim(str(.true.,b))//'F'//trim(str(.true.,f))
        select case(f)
        case(1)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:0,0:FUSS_domain%blk(b)%dim(2),0:FUSS_domain%blk(b)%dim(3)))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1,1:FUSS_domain%blk(b)%dim(2),1:FUSS_domain%blk(b)%dim(3)))
          do k = 0, FUSS_domain%blk(b)%dim(3); do j = 0, FUSS_domain%blk(b)%dim(2)
              IOwall(level) % block(bb) % mesh(1,0,j,k) = FUSS_domain % blk(b) % node(0,j,k) % c(1)
              IOwall(level) % block(bb) % mesh(2,0,j,k) = FUSS_domain % blk(b) % node(0,j,k) % c(2)
              IOwall(level) % block(bb) % mesh(3,0,j,k) = FUSS_domain % blk(b) % node(0,j,k) % c(3)
              ! Section to fool compiler...
              if (IOwall(level)%block(bb)%mesh(1,0,j,k)==0d0 .and. &
                  IOwall(level)%block(bb)%mesh(2,0,j,k)==0d0 .and. &
                  IOwall(level)%block(bb)%mesh(3,0,j,k)==0d0) &
              print*, IOwall(level) % block(bb) % mesh(:,0,j,k)
          enddo; enddo
        case(2)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:0,0:FUSS_domain%blk(b)%dim(2),0:FUSS_domain%blk(b)%dim(3)))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1,1:FUSS_domain%blk(b)%dim(2),1:FUSS_domain%blk(b)%dim(3)))
          do k = 0, FUSS_domain%blk(b)%dim(3); do j = 0, FUSS_domain%blk(b)%dim(2)
              IOwall(level) % block(bb) % mesh(:,0,j,k) = FUSS_domain % blk(b) % node(FUSS_domain%blk(b)%dim(1),j,k) % c
          enddo; enddo
        case(3)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:FUSS_domain%blk(b)%dim(1),0:0,0:FUSS_domain%blk(b)%dim(3)))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1:FUSS_domain%blk(b)%dim(1),1,1:FUSS_domain%blk(b)%dim(3)))
          do k = 0, FUSS_domain%blk(b)%dim(3); do i = 0, FUSS_domain%blk(b)%dim(1)
              IOwall(level) % block(bb) % mesh(:,i,0,k) = FUSS_domain % blk(b) % node(i,0,k) % c
          enddo; enddo
        case(4)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:FUSS_domain%blk(b)%dim(1),0:0,0:FUSS_domain%blk(b)%dim(3)))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1:FUSS_domain%blk(b)%dim(1),1,1:FUSS_domain%blk(b)%dim(3)))
          do k = 0, FUSS_domain%blk(b)%dim(3); do i = 0, FUSS_domain%blk(b)%dim(1)
              IOwall(level) % block(bb) % mesh(:,i,0,k) = FUSS_domain % blk(b) % node(i,FUSS_domain%blk(b)%dim(2),k) % c
          enddo; enddo
        case(5)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:FUSS_domain%blk(b)%dim(1),0:FUSS_domain%blk(b)%dim(2),0:0))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1:FUSS_domain%blk(b)%dim(1),1:FUSS_domain%blk(b)%dim(2),1))
          do j = 0, FUSS_domain%blk(b)%dim(2); do i = 0, FUSS_domain%blk(b)%dim(1)
              IOwall(level) % block(bb) % mesh(:,i,j,0) = FUSS_domain % blk(b) % node(i,j,0) % c
          enddo; enddo
        case(6)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:FUSS_domain%blk(b)%dim(1),0:FUSS_domain%blk(b)%dim(2),0:0))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1:FUSS_domain%blk(b)%dim(1),1:FUSS_domain%blk(b)%dim(2),1))
          do j = 0, FUSS_domain%blk(b)%dim(2); do i = 0, FUSS_domain%blk(b)%dim(1)
              IOwall(level) % block(bb) % mesh(:,i,j,0) = FUSS_domain % blk(b) % node(i,j,FUSS_domain%blk(b)%dim(3)) % c
          enddo; enddo
        end select
      endif
    enddo; enddo

    do b = 1, MOSE_domain % nb; do f = 1, 6
      if (MOSE_obj_io_bc%coupling_flag( b , f )) then
        bb = bb + 1
        IOwall(level)%block(bb)%name = trim(MOSE_phase_prefix)//'B'//trim(str(.true.,b))//'F'//trim(str(.true.,f))
        select case(f)
        case(1)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:0,0:MOSE_domain%blk(b)%dim(2),0:MOSE_domain%blk(b)%dim(3)))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1,1:MOSE_domain%blk(b)%dim(2),1:MOSE_domain%blk(b)%dim(3)))
          do k = 0, MOSE_domain%blk(b)%dim(3); do j = 0, MOSE_domain%blk(b)%dim(2)
              IOwall(level) % block(bb) % mesh(1,0,j,k) = MOSE_domain % blk(b) % node(0,j,k) % c(1)
              IOwall(level) % block(bb) % mesh(2,0,j,k) = MOSE_domain % blk(b) % node(0,j,k) % c(2)
              IOwall(level) % block(bb) % mesh(3,0,j,k) = MOSE_domain % blk(b) % node(0,j,k) % c(3)
              ! Section to fool compiler...
              if (IOwall(level)%block(bb)%mesh(1,0,j,k)==0d0 .and. &
                  IOwall(level)%block(bb)%mesh(2,0,j,k)==0d0 .and. &
                  IOwall(level)%block(bb)%mesh(3,0,j,k)==0d0) &
              print*, IOwall(level) % block(bb) % mesh(:,0,j,k)
          enddo; enddo
        case(2)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:0,0:MOSE_domain%blk(b)%dim(2),0:MOSE_domain%blk(b)%dim(3)))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1,1:MOSE_domain%blk(b)%dim(2),1:MOSE_domain%blk(b)%dim(3)))
          do k = 0, MOSE_domain%blk(b)%dim(3); do j = 0, MOSE_domain%blk(b)%dim(2)
              IOwall(level) % block(bb) % mesh(:,0,j,k) = MOSE_domain % blk(b) % node(MOSE_domain%blk(b)%dim(1),j,k) % c
          enddo; enddo
        case(3)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:MOSE_domain%blk(b)%dim(1),0:0,0:MOSE_domain%blk(b)%dim(3)))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1:MOSE_domain%blk(b)%dim(1),1,1:MOSE_domain%blk(b)%dim(3)))
          do k = 0, MOSE_domain%blk(b)%dim(3); do i = 0, MOSE_domain%blk(b)%dim(1)
              IOwall(level) % block(bb) % mesh(:,i,0,k) = MOSE_domain % blk(b) % node(i,0,k) % c
          enddo; enddo
        case(4)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:MOSE_domain%blk(b)%dim(1),0:0,0:MOSE_domain%blk(b)%dim(3)))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1:MOSE_domain%blk(b)%dim(1),1,1:MOSE_domain%blk(b)%dim(3)))
          do k = 0, MOSE_domain%blk(b)%dim(3); do i = 0, MOSE_domain%blk(b)%dim(1)
              IOwall(level) % block(bb) % mesh(:,i,0,k) = MOSE_domain % blk(b) % node(i,MOSE_domain%blk(b)%dim(2),k) % c
          enddo; enddo
        case(5)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:MOSE_domain%blk(b)%dim(1),0:MOSE_domain%blk(b)%dim(2),0:0))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1:MOSE_domain%blk(b)%dim(1),1:MOSE_domain%blk(b)%dim(2),1))
          do j = 0, MOSE_domain%blk(b)%dim(2); do i = 0, MOSE_domain%blk(b)%dim(1)
              IOwall(level) % block(bb) % mesh(:,i,j,0) = MOSE_domain % blk(b) % node(i,j,0) % c
          enddo; enddo
        case(6)
          allocate(IOwall(level)%block(bb)%mesh(1:3,0:MOSE_domain%blk(b)%dim(1),0:MOSE_domain%blk(b)%dim(2),0:0))
          allocate(IOwall(level)%block(bb)%vars(1:hydra_obj_io%Onwall,1:MOSE_domain%blk(b)%dim(1),1:MOSE_domain%blk(b)%dim(2),1))
          do j = 0, MOSE_domain%blk(b)%dim(2); do i = 0, MOSE_domain%blk(b)%dim(1)
              IOwall(level) % block(bb) % mesh(:,i,j,0) = MOSE_domain % blk(b) % node(i,j,MOSE_domain%blk(b)%dim(3)) % c
          enddo; enddo
        end select
      endif
    enddo; enddo

  end subroutine Initialize_Wall_File



  subroutine Write_Wall_Solution( FUSS_domain, MOSE_domain, file, level )
    use Lib_VTK
    use Lib_Tecplot
    use hydraMF_Lib_Ghost, only: Fill_Coupled_Ghost_Cell
    use hydraMF_Mod_CouplingExchange, only: exchange_coupling_Tg_P, exchange_coupling_Pg_matID
    use hydra_Parameters_m
    use MOSE_Advanced_Types_m
    use FUSS_Advanced_Types_m
    use strings, only: parse
    implicit none
    type(FUSS_domain_type), intent(inout)  :: FUSS_domain
    type(MOSE_domain_type), intent(inout)  :: MOSE_domain
    character(len=llen_), intent(in)       :: file
    integer, intent(in)                    :: level
    ! Local
    character(len=llen_) :: path
    character(len=llen_) :: localpath_vtk
    integer              :: E_IO
    character(len=clen_) :: format(2)


    ! bc%Tg / bc%Pg still hold the stencil of the last BC_Coupled_Fluxes call, which ran
    ! BEFORE the last solver update: refresh it, so that the wall file is built from the
    ! current state of both solvers and the two sides of an interface report the same Tw.
    ! Both exchanges are no-ops in serial and on a single rank; every rank reaches this
    ! point, so the point-to-point pairing stays matched.
    call exchange_coupling_Tg_P    ( FUSS_domain, MOSE_domain, level )
    call exchange_coupling_Pg_matID( FUSS_domain, MOSE_domain, level )
    call Fill_Coupled_Ghost_Cell   ( FUSS_domain, MOSE_domain, level )

    ! Update IOwall variables
    call Extract_Properties_From_BC( FUSS_domain, MOSE_domain, level )


    ! Only rank 0 writes the consolidated wall output file: Extract_Properties_From_BC
    ! has already reduced every rank's contribution onto it.
    if (mpi_is_root) then
      path = 'OUTPUT/'
      call parse(hydra_obj_io%coupling_format,' ', format)
      
      ! Write the IOwall accordingly to the solution format
      E_IO = 0
      select case(trim(format(1)))
        case('vtk')
        IOwall(level)%vtk%format = trim(format(2))
        localpath_vtk = trim(path)//'vtk/'
        call execute_command_line('mkdir -p '//trim(localpath_vtk))
        !TODO: manca time per time-accurate simulation
        E_IO = vtk_write_structured_multiblock(orion=IOwall(level),vtspath=trim(localpath_vtk)//trim(file), &
                                                                  vtmpath=trim(path)//trim(file),varnames=hydra_obj_io%Owallnames)
      case('tecplot')
        IOwall(level)%tec%format = trim(format(2))
        E_IO = tec_write_structured_multiblock(orion=IOwall(level),varnames=hydra_obj_io%Owallnames,filename=trim(path)//trim(file)//trim(IOwall(level)%tec%extension))
      end select
      ! A failed write (disk full, quota, permission) leaves a cut file: say so, and go on (the next output may
      ! succeed), as the writers of MOSE
      if ( E_IO /= 0 ) write(*,'(A,I0,A)') ' [WARNING] '//trim(path)//trim(file)//' was not written (status ', E_IO, &
                                           '): disk full, quota or permission?'
    endif

  end subroutine Write_Wall_Solution



  subroutine Extract_Properties_From_BC ( FUSS_domain, MOSE_domain, level )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m
    use FUSS_Advanced_Types_m
    use FUSS_Global_m
    use hydraMF_Lib_BC_Coupled_Wall_Temperature, only: FUSS_BC_Coupled_Wall_Temperature, MOSE_BC_Coupled_Wall_Temperature
    use hydraMF_Lib_Coupling_Segments, only: Segment_Wall_Output_FUSS, Segment_Wall_Output_MOSE, &
                                             Update_Coupling_Segment_Partners
    use hydraMF_Mod_CouplingExchange, only: is_FUSS_bc_local_local, is_MOSE_bc_local_local, &
                                            get_F_remote_P, get_M_remote_matID, &
                                            get_k_wall_FUSS, get_k_wall_MOSE, &
                                            get_partner_half_FUSS, get_partner_half_MOSE
    use MOSE_Lib_BC_Fluxes_GSI_Coupled, only: Coupled_Wall_State, Pyrolysis_Gas
    use hydraMF_Lib_Ablation, only: Handed_Wall
#ifdef USE_MPI                                      
    use FUSS_Mod_MPI, only: FUSS_block_owner => block_owner, mpi_rank_, mpi_is_root, mpi_reduce_sum_r8_array
    use MOSE_Mod_MPI, only: MOSE_block_owner => block_owner
#endif   
    implicit none
    type(FUSS_domain_type), intent(inout) :: FUSS_domain
    type(MOSE_domain_type), intent(inout) :: MOSE_domain
    integer, intent(in)                   :: level
    ! Local
    real(R8), dimension(8) :: Ovar
    real(R8) :: hw(2)            ! what a 307 face hands its partner: T_w, mdot
    integer  :: f, lower, upper, i, b, bb, Bm, Im, Jm, Km, Fm, Bs, Is, Js, Ks, Fs
    integer :: n_wall_total, MOSE_n_wall_total, wall_i
    integer :: nF, nM            ! values per wall entry: FUSS Tw qw (+ mdot), MOSE y+ .. qw (+ mdot)
    real(R8), allocatable :: FUSS_wall_buf(:), MOSE_wall_buf(:)
    real(R8) :: FUSS_new_flux, MOSE_new_flux(nprim)
    real(R8) :: P_con(nsc), matID_con, A_con, Teff_con
    real(R8), pointer :: p_remote(:)
     
    nF = hydra_obj_io%Onwall - 5
    nM = hydra_obj_io%Onwall

    ! 104: current partner cells for the segments, also across ranks (collective)
    call Update_Coupling_Segment_Partners ( FUSS_domain, MOSE_domain, level )

    ! FUSS
    n_wall_total = 0
    do b = 1, FUSS_domain%nb
      do f = 1, 6
        if (FUSS_obj_io_bc%coupling_flag(b,f)) n_wall_total = n_wall_total + FUSS_domain%n_bf(b,f)
      end do
    end do

    allocate(FUSS_wall_buf(nF * n_wall_total))
    FUSS_wall_buf = 0d0
   
    ! Each rank computes Ovar only for its local blocks
    upper = 0; wall_i = 0
    do b = 1, FUSS_domain % nb
      do f = 1, 6
        lower = upper + 1                        ! Update lower bound
        upper = upper + FUSS_domain % n_bf(b,f)  ! Upper bound: add number of cells on face f of block b

        do i = lower, upper
          Ovar = 0d0
          select case ( FUSS_domain % bc(i) % type )
            case (103)
              Bm  = FUSS_domain % bc(i) % b
              wall_i = wall_i + 1
#ifdef USE_MPI
              ! Skip entries whose FUSS primary block is not on this rank.
              if (allocated(FUSS_block_owner)) then
                if (FUSS_block_owner(Bm) /= mpi_rank_) cycle
              end if
#endif
              Im  = FUSS_domain % bc(i) % i
              Jm  = FUSS_domain % bc(i) % j
              Km  = FUSS_domain % bc(i) % k
              Fm  = FUSS_domain % bc(i) % f
              Bs  = FUSS_domain % bc(i) % bs
              Is  = FUSS_domain % bc(i) % is
              Js  = FUSS_domain % bc(i) % js
              Ks  = FUSS_domain % bc(i) % ks
              Fs  = FUSS_domain % bc(i) % fs
             
              ! Get P(1:nsc) of MOSE secondary cell: local or remote cache.
#ifdef USE_MPI
              if (allocated(MOSE_block_owner) .and. MOSE_block_owner(Bs) /= mpi_rank_) then
                p_remote => get_F_remote_P(level, i)
                if (associated(p_remote)) then
                  P_con(1:nsc) = p_remote(1:nsc)
                else
                  P_con(1:nsc) = MOSE_domain % blk(Bs) % P(1:nsc, Is, Js, Ks)
                end if
              else
                P_con(1:nsc) = MOSE_domain % blk(Bs) % P(1:nsc, Is, Js, Ks)
              end if
#else
              P_con(1:nsc) = MOSE_domain % blk(Bs) % P(1:nsc, Is, Js, Ks)
#endif
              ! Same mirrored wall conductivity and same partner half of the balance
              ! the solver used, so the wall file reports the temperature and the flux
              ! that were actually applied.
              call get_partner_half_FUSS(level, i, A_con, Teff_con)
              call FUSS_BC_Coupled_Wall_Temperature( Im, Jm, Km, Fm, FUSS_domain % blk(Bm), &
                                          P_con, FUSS_domain%bcv(FUSS_domain%bc(i)%val)%Tg(1), A_con, Teff_con, &
                                          FUSS_new_flux, Ovar(6:7), &
                                          k_fluid_wall = get_k_wall_FUSS(level, i) )
           
              FUSS_wall_buf(nF*(wall_i-1)+1 : nF*(wall_i-1)+2) = Ovar(6:7)

            case (104)
              Bm  = FUSS_domain % bc(i) % b
              wall_i = wall_i + 1
#ifdef USE_MPI
              if (allocated(FUSS_block_owner)) then
                if (FUSS_block_owner(Bm) /= mpi_rank_) cycle
              end if
#endif

              ! 104: the segments of the face, averaged by area (hydraMF_Lib_Coupling_Segments)
              call Segment_Wall_Output_FUSS ( FUSS_domain, level, i, Ovar(6:7) )

              FUSS_wall_buf(nF*(wall_i-1)+1 : nF*(wall_i-1)+2) = Ovar(6:7)

            case (307)
              Bm  = FUSS_domain % bc(i) % b
              wall_i = wall_i + 1
#ifdef USE_MPI
              if (allocated(FUSS_block_owner)) then
                if (FUSS_block_owner(Bm) /= mpi_rank_) cycle
              end if
#endif
              ! The stored surface balance of the coupled ablating wall (the face's row of FUSS's table
              ! of ablating walls; no kernel runs here), as
              ! FUSS's own wall output does, and the gas mass flux the face hands its partner
              Ovar(6:7) = [ FUSS_domain % bca(FUSS_domain % bc(i) % aux) % Tw_prev, &
                            FUSS_domain % bca(FUSS_domain % bc(i) % aux) % qw_last ]
              hw        = Handed_Wall ( FUSS_domain, i )
              Ovar(8)   = hw(2)
              FUSS_wall_buf(nF*(wall_i-1)+1 : nF*wall_i) = Ovar(6:5+nF)
          end select
        enddo

      enddo ! face
    enddo ! block

    ! Reduce FUSS_wall_buf to root. Each cell is owned by exactly one rank, so SUM gives
    ! correct values.
    call mpi_reduce_sum_r8_array(FUSS_wall_buf, nF*n_wall_total)

    ! Root fills IOwall from the gathered buffer
    if (mpi_is_root) then
      upper = 0; wall_i = 0; bb = 0
      do b = 1, FUSS_domain%nb
        do f = 1, 6
          lower = upper + 1
          upper = upper + FUSS_domain%n_bf(b,f)
          if (.not. FUSS_obj_io_bc%coupling_flag(b,f)) cycle
          bb = bb + 1

          do i = lower, upper
            ! Count exactly the entries the first loop counted (103, 104 and the coupled
            ! ablating wall 307): a face flagged as coupled may still carry entries of other
            ! types, and taking them in would shift the buffer for the whole rest of the block.
            if (FUSS_domain%bc(i)%type /= 103 .and. FUSS_domain%bc(i)%type /= 104 .and. &
                FUSS_domain%bc(i)%type /= 307) cycle
            wall_i = wall_i + 1
            Ovar(6:5+nF) = FUSS_wall_buf(nF*(wall_i-1)+1 : nF*wall_i)

            select case(f)
              case(1,2); im = 1                    ; jm = FUSS_domain%bc(i)%j ; km = FUSS_domain%bc(i)%k
              case(3,4); im = FUSS_domain%bc(i)% i ; jm = 1                   ; km = FUSS_domain%bc(i)%k
              case(5,6); im = FUSS_domain%bc(i)% i ; jm = FUSS_domain%bc(i)%j ; km = 1
            end select
            IOwall(level)%block(bb)%vars(1:5, im, jm, km) = 1786.25d-10
            IOwall(level)%block(bb)%vars(6:7, im, jm, km) = Ovar(6:7)
            if (nF == 3) IOwall(level)%block(bb)%vars(8, im, jm, km) = Ovar(8)

        enddo

        enddo ! face
      enddo ! block
    endif
    
    deallocate(FUSS_wall_buf)
    
    ! MOSE
    MOSE_n_wall_total = 0
    do b = 1, MOSE_domain%nb
      do f = 1, 6
        if (MOSE_obj_io_bc%coupling_flag(b,f)) MOSE_n_wall_total = MOSE_n_wall_total + MOSE_domain%n_bf(b,f)
      end do
    end do

    allocate(MOSE_wall_buf(nM * MOSE_n_wall_total))
    MOSE_wall_buf = 0d0
    ! MOSE
    upper = 0; wall_i = 0
    do b = 1, MOSE_domain % nb
      do f = 1, 6
        lower = upper + 1                        ! Update lower bound
        upper = upper + MOSE_domain % n_bf(b,f)  ! Upper bound: add number of cells on face f of block b

        do i = lower, upper
          Ovar = 0d0
          select case ( MOSE_domain % bc(i) % type )
            case (103)
              Bm  = MOSE_domain % bc(i) % b
              wall_i = wall_i + 1
#ifdef USE_MPI
              ! Skip entries whose MOSE primary block is not on this rank.
              if (allocated(MOSE_block_owner)) then
                if (MOSE_block_owner(Bm) /= mpi_rank_) cycle
              end if
#endif
              Im  = MOSE_domain % bc(i) % i
              Jm  = MOSE_domain % bc(i) % j
              Km  = MOSE_domain % bc(i) % k
              Fm  = MOSE_domain % bc(i) % f
              if ( MOSE_domain % bc(i) % blowing ) then
                ! Partner of a coupled ablating wall (FUSS 307): the wall temperature it was
                ! given, the heat flux into the gas there (minus the heat it puts into the wall),
                ! its pressure, and what it blew, into the gas as MOSE's wall output gives qw and
                ! mdot on every face (Compute_Wall_Properties; a zero as +0, as there), and y+
                ! and the wall stress of its wall flux (Partner_Wall_Stress). No conduction kernel.
                if ( MOSE_domain % bc(i) % mdot_blown > 0d0 ) then
                  call Coupled_Wall_State ( Im, Jm, Km, Fm, MOSE_domain % blk(Bm), MOSE_domain % bc(i) % Tw, &
                                            Ovar(7), Ovar(5), y_wall = Pyrolysis_Gas ( MOSE_domain % bc(i) % Tw ) )
                  call Partner_Wall_Stress ( Im, Jm, Km, Fm, MOSE_domain % blk(Bm), MOSE_domain % bc(i) % Tw, &
                                             MOSE_domain % bc(i) % mdot_blown, Ovar(1:4), &
                                             y_wall = Pyrolysis_Gas ( MOSE_domain % bc(i) % Tw ) )
                else
                  call Coupled_Wall_State ( Im, Jm, Km, Fm, MOSE_domain % blk(Bm), MOSE_domain % bc(i) % Tw, &
                                            Ovar(7), Ovar(5) )
                  call Partner_Wall_Stress ( Im, Jm, Km, Fm, MOSE_domain % blk(Bm), MOSE_domain % bc(i) % Tw, &
                                             MOSE_domain % bc(i) % mdot_blown, Ovar(1:4) )
                endif
                Ovar(7) = merge ( - Ovar(7), 0d0, Ovar(7) /= 0d0 )
                Ovar(6) = MOSE_domain % bc(i) % Tw
                Ovar(8) = MOSE_domain % bc(i) % mdot_blown
                MOSE_wall_buf(nM*(wall_i-1)+1 : nM*wall_i) = Ovar(1:nM)
                cycle
              endif
              Bs  = MOSE_domain % bc(i) % bs
              Is  = MOSE_domain % bc(i) % is
              Js  = MOSE_domain % bc(i) % js
              Ks  = MOSE_domain % bc(i) % ks
              Fs  = MOSE_domain % bc(i) % fs
              ! Get matID of FUSS secondary cell: local or remote cache.
#ifdef USE_MPI
              if (allocated(FUSS_block_owner) .and. FUSS_block_owner(Bs) /= mpi_rank_) then
                matID_con = get_M_remote_matID(level, i)
              else
                matID_con = FUSS_domain % blk(Bs) % matID(Is, Js, Ks)
              end if
#else
              matID_con = FUSS_domain % blk(Bs) % matID(Is, Js, Ks)
#endif
              ! k_fluid_wall only: the store must not be advanced from the I/O path.
              call get_partner_half_MOSE(level, i, A_con, Teff_con)
              call MOSE_BC_Coupled_Wall_Temperature( Im, Jm, Km, Fm, MOSE_domain % blk(Bm), &
                                          matID_con, MOSE_domain%bc(i)%Pg(1,1), A_con, Teff_con, &
                                          MOSE_new_flux, Ovar, &
                                          k_fluid_wall = get_k_wall_MOSE(level, i), &
                                          k_rough = MOSE_domain%bc(i)%k_rough )
             
              MOSE_wall_buf(nM*(wall_i-1)+1 : nM*wall_i) = Ovar(1:nM)

            case (104)
              Bm  = MOSE_domain % bc(i) % b
              wall_i = wall_i + 1
#ifdef USE_MPI
              if (allocated(MOSE_block_owner)) then
                if (MOSE_block_owner(Bm) /= mpi_rank_) cycle
              end if
#endif

              ! 104: the segments of the face, averaged by area (hydraMF_Lib_Coupling_Segments)
              call Segment_Wall_Output_MOSE ( MOSE_domain, level, i, Ovar )

              MOSE_wall_buf(nM*(wall_i-1)+1 : nM*wall_i) = Ovar(1:nM)

          end select
        enddo

      enddo ! face
    enddo ! block

    ! Reduce MOSE_wall_buf to root. Each cell is owned by exactly one rank, so SUM gives
    ! correct values.
    call mpi_reduce_sum_r8_array(MOSE_wall_buf, nM*MOSE_n_wall_total)

    ! Root fills IOwall from the gathered buffer
    if (mpi_is_root) then
      upper = 0; wall_i = 0
      do b = 1, MOSE_domain%nb
        do f = 1, 6
          lower = upper + 1
          upper = upper + MOSE_domain%n_bf(b,f)
          if (.not.  MOSE_obj_io_bc%coupling_flag(b,f)) cycle
          bb = bb + 1

          do i = lower, upper
            if (MOSE_domain%bc(i)%type /= 103 .and. MOSE_domain%bc(i)%type /= 104) cycle
            wall_i = wall_i + 1
            Ovar(1:nM) = MOSE_wall_buf(nM*(wall_i-1)+1 : nM*wall_i)

            select case(f)
              case(1,2); im = 1                    ; jm = MOSE_domain%bc(i)%j ; km = MOSE_domain%bc(i)%k
              case(3,4); im = MOSE_domain%bc(i)% i ; jm = 1                   ; km = MOSE_domain%bc(i)%k
              case(5,6); im = MOSE_domain%bc(i)% i ; jm = MOSE_domain%bc(i)%j ; km = 1
            end select
            IOwall(level)%block(bb)%vars(1,im, jm, km)    = Ovar(1)
            IOwall(level)%block(bb)%vars(2:5, im, jm, km) = Ovar(2:5)
            IOwall(level)%block(bb)%vars(6:7, im, jm, km) = Ovar(6:7)
            if (nM == 8) IOwall(level)%block(bb)%vars(8, im, jm, km) = Ovar(8)
        

          enddo

        enddo ! face
      enddo ! block
    endif

    deallocate(MOSE_wall_buf)
    
  end subroutine Extract_Properties_From_BC


  subroutine Partner_Wall_Stress ( Im, Jm, Km, Fm, Blk, T_w, mdot_in, wall, y_wall )
    !< y+ and the wall stress (tauX tauY tauZ) of the MOSE partner of a coupled ablating wall,
    !< without side effects. They are those of the wall flux the face lays down: MOSE's
    !< Ablation_Wall_Fluxes (MOSE_Lib_BC_Fluxes_GSI_Core) while it blows or sucks mdot_in
    !< (the velocity gradient relative to the blowing velocity mdot/rho_wall along the normal,
    !< Stress_Vector at the wall viscosity of Wall_Gas_State, Compute_Wall_Properties's y+ at
    !< half the cell). With nothing crossing the face (mdot_in = 0) the same expressions are
    !< those of BC_Wall_Temperature, the impermeable wall at T_w the face then is. The stress is
    !< written as MOSE writes every wall row (Compute_Wall_Properties, into = -modfm2): the traction
    !< of the gas on the wall, with the normal into the gas. 0 for Euler, which has no wall stress.
    use MOSE_Global_m,         only: nsc, nprim, nu, nw, np, nrans, model
    use MOSE_Advanced_Types_m, only: MOSE_block_type
    use MOSE_Lib_Fluid,        only: Stress_Vector
    use MOSE_Lib_BC_Fluxes,    only: Compute_Wall_Properties
    use MOSE_Lib_BC_Fluxes_GSI_Core, only: wall_face_t, Get_Wall_Face, Wall_Gas_State
    use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot
    implicit none
    integer, intent(in) :: Im, Jm, Km, Fm
    type(MOSE_block_type), intent(in) :: Blk
    real(R8), intent(in)  :: T_w                      !< the face's wall temperature
    real(R8), intent(in)  :: mdot_in                  !< the mass flux it passed (< 0: suction)
    real(R8), intent(out) :: wall(4)                  !< y+, tauX, tauY, tauZ
    real(R8), intent(in), dimension(1:nsc), optional :: y_wall !< the blown gas, while it blows
    ! Local
    type(wall_face_t) :: face
    real(R8) :: Prim(nprim), rho, Rgas, T_cell, rho_wall, roi_wall(nsc), mu_wall, k_wall, grad_T(3), q_conv
    real(R8) :: mdot, Blowing(3), Gradient(3,3), Stress(3), Ovar(8)
    real(R8) :: Rans_wall(max(nrans,1))       ! the turbulence variables of the stress: zero at the wall

    wall = 0d0
    if ( model == 0 ) return

    call Get_Wall_Face ( Im, Jm, Km, Fm, Blk, face )
    Prim = Blk % P(:,Im,Jm,Km)
    call co_rotot_Rtot ( Prim(1:nsc), rho, Rgas )
    T_cell = Prim(np) / ( rho * Rgas )
    if ( present(y_wall) ) then
      call Wall_Gas_State ( face, Prim, rho, Rgas, T_cell, T_w, &
                            rho_wall, roi_wall, mu_wall, k_wall, grad_T, q_conv, y_wall = y_wall )
    else
      call Wall_Gas_State ( face, Prim, rho, Rgas, T_cell, T_w, &
                            rho_wall, roi_wall, mu_wall, k_wall, grad_T, q_conv )
    endif

    ! Signed by the face orientation, as BC_Coupled_Blowing passes it
    mdot = mdot_in * (-face % modfm2)
    Blowing = mdot / rho_wall * face % normal
    Gradient = 0d0
    Gradient(:,face % dir) = ( Prim(nu:nw) - Blowing ) * face % modfm3
    Gradient = matmul ( Gradient, face % M )
    Rans_wall = 0d0                           ! as MOSE's Ablation_Wall_Fluxes (MOSE_Lib_BC_Fluxes_GSI_Core)
    Stress = Stress_Vector ( Gradient, face % normal, mu_wall, 0d0, Rans_wall )

    Ovar = 0d0
    call Compute_Wall_Properties ( stress=Stress, pw=Prim(np), into=-face % modfm2, &
                                   y=Blk % dl(Im,Jm,Km) % c(face % dir) * 0.5d0, &
                                   rhow=rho_wall, mu=mu_wall, exit_array=Ovar )
    wall = Ovar(1:4)

  end subroutine Partner_Wall_Stress
  
end module hydraMF_IO_Wall