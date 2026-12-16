!> The common outputs [HYDRA-IO] times: sol-dcoupling in the cycles that do not share their steps (MOSE, IGLOO and ICE
!  at the end of every K-th coupling step of the run), sol-diter and sol-dtime in the shared steps (MOSE and ICE). Each
!  solver keeps the outputs of its own interval: the two add up. The schedule calls these (hydra_MI2).
module hydraMI2_Output
  use iso_fortran_env, only: R8 => real64

  implicit none
  private
  public :: Common_Output, Hydra_Output_Due, Write_MOSE_Output, Write_ICE_Output, IGLOO_Output_Tag

contains

  !> Coupling step n of the run, counted over its cycles, is a common output of [HYDRA-IO] sol-dcoupling.
  logical function Common_Output ( n ) result( due )
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    implicit none
    integer, intent(in) :: n

    due = .false.
    if ( hydra_MI2_obj%dcoupling_given ) due = mod(n, hydra_MI2_obj%sol_dcoupling) == 0

  end function Common_Output


  !> A shared step from MOSE iteration it0 and time t0 to it1 and t1 reached a multiple of [HYDRA-IO] sol-diter or of
  !  sol-dtime; false without them. Times are >= 0.
  logical function Hydra_Output_Due ( it0, it1, t0, t1 ) result( due )
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    implicit none
    integer,  intent(in) :: it0, it1
    real(R8), intent(in) :: t0, t1

    due = .false.
    if ( .not. hydra_MI2_obj%diter_given ) return
    due = it1 / hydra_MI2_obj%sol_diter > it0 / hydra_MI2_obj%sol_diter .or. &
          aint(t1 / hydra_MI2_obj%sol_dtime) > aint(t0 / hydra_MI2_obj%sol_dtime)

  end function Hydra_Output_Due


  !> MOSE's solution on its finest grid, as MOSE_postprocess writes an output of its own there (TODO = 2): the solution
  !  time, the next output number, numbered names with sol-overwrite = false, the wall file, the diagnostic in
  !  pseudo-time.
  subroutine Write_MOSE_Output ( simulation )
    use MOSE_Advanced_Types_m, only: MOSE_simulation_type
    use MOSE_Config_Types_m,   only: obj_io, obj_time_scheme, obj_sim_param
    use MOSE_Global_m,         only: MOSE_phase_prefix
    use MOSE_Parameters_m,     only: llen
    use MOSE_IO_Solution,      only: Write_Solution
    use MOSE_IO_Wall,          only: IOwall, Write_Wall_Solution
    use MOSE_Mod_Diagnostic,   only: Write_Diagnostic
    implicit none
    type(MOSE_simulation_type), intent(inout) :: simulation
    character(len=llen) :: solfile, wallfile, dgsfile
    character(len=16)   :: num

    if ( obj_time_scheme%time_accurate ) then
      simulation%IOfield(1)%solutiontime = simulation%domain(1)%time
      IOwall(1)%solutiontime             = simulation%domain(1)%time
    else
      simulation%IOfield(1)%solutiontime = -real(obj_sim_param%iter_general, R8)
      IOwall(1)%solutiontime             = -real(obj_sim_param%iter_general, R8)
    endif
    obj_io%output_number = obj_io%output_number + 1
    num = ''
    if ( .not. obj_io%sol_overwrite ) write(num,'(I0)') obj_io%output_number
    solfile  = '/'//trim(MOSE_phase_prefix)//'field'//trim(num)
    wallfile = '/'//trim(MOSE_phase_prefix)//'wall'//trim(num)
    dgsfile  = '/'//trim(MOSE_phase_prefix)//'diagnostic'//trim(num)
    write(*,*) ' ... writing [HYDRA-IO] solution'
    call Write_Solution( simulation%domain(1), simulation%IOfield(1), solfile )
    if ( obj_io%write_wall ) call Write_Wall_Solution( simulation%domain(1), wallfile )
    if ( .not. obj_time_scheme%time_accurate ) &
      call Write_Diagnostic( simulation%domain(1), simulation%IOfield(1), dgsfile )

  end subroutine Write_MOSE_Output


  !> ICE's solution, as ICE_postprocess writes an output of its own (TODO = 2; ICE runs on one level in MI2): the
  !  solution time, the next output number, numbered names with sol-overwrite = false, the residual field in pseudo-time.
  subroutine Write_ICE_Output ( simulation )
    use ICE_Advanced_Types_m, only: ICE_simulation_type
    use ICE_Config_Types_m,   only: obj_io, obj_time_scheme, obj_sim_param
    use ICE_Global_m,         only: ICE_phase_prefix
    use ICE_Parameters_m,     only: llen
    use ICE_IO_Solution,      only: write_solution
    use ICE_Mod_Diagnostic,   only: Write_Diagnostic
    implicit none
    type(ICE_simulation_type), intent(inout) :: simulation
    character(len=llen) :: solfile, dgsfile
    character(len=16)   :: num

    if ( obj_time_scheme%time_accurate ) then
      simulation%ODP(1)%solutiontime = simulation%domain(1)%time
    else
      simulation%ODP(1)%solutiontime = -real(obj_sim_param%iter_general, R8)
    endif
    obj_io%output_number = obj_io%output_number + 1
    num = ''
    if ( .not. obj_io%sol_overwrite ) write(num,'(I0)') obj_io%output_number
    solfile = trim(ICE_phase_prefix)//'field'//trim(num)
    dgsfile = trim(ICE_phase_prefix)//'residuals'//trim(num)
    write(*,*) ' ... writing [HYDRA-IO] solution'
    call write_solution( simulation%domain(1), simulation%ODP(1), solfile, obj_io%sol_fmt )
    if ( .not. obj_time_scheme%time_accurate ) &
      call Write_Diagnostic( simulation%domain(1), simulation%ODP(1), dgsfile )

  end subroutine Write_ICE_Output


  !> The tag of IGLOO's files of a writing sweep: none with [MOSE-IO] sol-overwrite = true and on the run's last sweep;
  !  '-' and MOSE's output number when MOSE wrote its solution of the same state in this coupling step (paired); else
  !  '-step' and the coupling step of the run.
  function IGLOO_Output_Tag ( last, paired, n_step ) result( tag )
    use MOSE_Config_Types_m, only: obj_io
    implicit none
    logical, intent(in) :: last, paired
    integer, intent(in) :: n_step
    character(len=:), allocatable :: tag
    character(len=16) :: num

    tag = ''
    if ( last .or. obj_io%sol_overwrite ) return
    if ( paired ) then
      write(num,'(I0)') obj_io%output_number
      tag = '-'//trim(num)
    else
      write(num,'(I0)') n_step
      tag = '-step'//trim(num)
    endif

  end function IGLOO_Output_Tag

end module hydraMI2_Output
