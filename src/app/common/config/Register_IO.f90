module hydra_Read_IO
  use iso_fortran_env, only: I4 => int32, R8 => real64
  
  implicit none
  private
  public :: Register_IO_Fields, Check_Atomic_Output, Atomic_Output_Refusal


contains


  subroutine Register_IO_Fields()
    use hydra_Input_Registry
    use hydra_Config_Types_m, only: hydra_obj_io
    implicit none
    ! Local
    character(len=:), allocatable :: section

    hydra_obj_io%warning_message = 'none'
    hydra_obj_io%error_message   = 'none'
    hydra_obj_io%description     = 'none'

    section = 'HYDRA-IO'
    
    ! IO options
    call reg%add( section, 'coupling-format',    hydra_obj_io%coupling_format, 'tecplot ascii', 'Solution (OUTPUT/field.*) format', 'tecplot ascii, tecplot binary, vtk ascii, vtk raw', .false. )
    call reg%add( section, 'coupling-diter',     hydra_obj_io%coupling_diter, '1000000000', 'Coupling solution output iter frequency', '> 0', .false. )
    call reg%add( section, 'coupling-dtime',     hydra_obj_io%coupling_dtime, '1e30', 'Coupling solution output time frequency', '> 0', .false. )
    call reg%add( section, 'coupling-overwrite', hydra_obj_io%coupling_overwrite, 'true', 'Overwrite coupling solution files', 'true, false', .false. )
    call reg%add( section, 'coupling-wall',      hydra_obj_io%coupling_wall, 'false', 'Use coupling wall boundary conditions', 'true, false', .false. )

    ! Shell options
    call reg%add( section, 'ini-diter', hydra_obj_io%ini_diter, '1000', 'input.ini update iter frequency', '> 0', .false. )

    ! Wall-clock instrumentation of the coupling loop
    call reg%add( section, 'timer-diter', hydra_obj_io%timer_diter, '0', 'Coupling-step timing report frequency (0 = off)', '>= 0', .false. )

    ! How each whole output file replaces the previous one: the coupler's own files, and the default of the solvers
    call reg%add( section, 'atomic-output', hydra_obj_io%atomic_output, 'true', &
                  'Whole output files written under a temporary name, synced and renamed over the previous one (true), '// &
                  'without the sync (nosync) or in place (false): the coupler''s own files, and the default of '// &
                  'each solver whose own atomic-output is absent', 'true, nosync, false', .false. )

  end subroutine Register_IO_Fields


  !> [HYDRA-IO] atomic-output is one of its values: else the run stops at its start (Atomic_Output_Refusal).
  subroutine Check_Atomic_Output()
    implicit none
    character(len=:), allocatable :: refusal

    refusal = Atomic_Output_Refusal()
    if ( len(refusal) == 0 ) return
    write(*,'(A)') refusal
    error stop 1

  end subroutine Check_Atomic_Output


  !> The error line when [HYDRA-IO] atomic-output is not one of its values, else empty: the caller writes it and stops
  !  (hydra-MI2 stops every MPI rank together).
  function Atomic_Output_Refusal() result( refusal )
    use hydra_Config_Types_m, only: hydra_obj_io
    implicit none
    character(len=:), allocatable :: refusal

    select case ( trim(hydra_obj_io%atomic_output) )
    case ( 'true', 'nosync', 'false' )
      refusal = ''
    case default
      refusal = '[ERROR] [HYDRA-IO] atomic-output = '//trim(hydra_obj_io%atomic_output)// &
                ' is not one of true, nosync, false'
    end select

  end function Atomic_Output_Refusal


end module hydra_Read_IO
