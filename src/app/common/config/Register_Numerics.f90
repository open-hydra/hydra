module hydra_Read_Numerics
  use iso_fortran_env, only: I4 => int32, R8 => real64
  
  implicit none
  private
  public :: Register_Numerics


contains

  subroutine Register_Numerics (nmgl)
    implicit none
    ! Local
    integer, intent(in)  :: nmgl

    !! ------------------------------------------------------
    !! Space Scheme ------------------------------------------
    !! ------------------------------------------------------

    ! Multigrid levels --------------------------------------
    call Register_Multigrid_Levels(nmgl)

    !! ------------------------------------------------------
    !! ------------------------------------------------------

  end subroutine Register_Numerics


  subroutine Register_Multigrid_Levels(nmgl)
    use hydra_Input_Registry
    use hydra_Config_Types_m, only: hydra_obj_multigrid
    use hydra_Parameters_m
    use IR_precision
    implicit none
    integer, intent(in)  :: nmgl
    character(len=llen_) :: option
    integer :: m

    hydra_obj_multigrid%warning_message = 'none'
    hydra_obj_multigrid%error_message   = 'none'
    hydra_obj_multigrid%description     = 'none'

    ! Allocate iteration threshold array for each level
    hydra_obj_multigrid%MGL = max(nmgl, 1)
    allocate( hydra_obj_multigrid%iter_threshold(hydra_obj_multigrid%MGL) )
    hydra_obj_multigrid%iter_threshold = 0

    ! Register per-level iteration parameters (level1-iter, level2-iter, level3-iter, ...)
    do m = 1, hydra_obj_multigrid%MGL
      write(option,'(A5,I0,A5)') 'level', m, '-iter'
      call reg%add( 'HYDRA-Multigrid', trim(option), hydra_obj_multigrid%iter_threshold(m), '0', 'Iterations for multigrid level '//trim(str(.true.,m)), '>= 0', .true. )
    enddo

    ! Coupled FAS cycle (hydra-AF, hydra-MF); the damping and cycle-turbulence keys stay the gas solver's own
    call reg%add( 'HYDRA-Multigrid', 'cycle', hydra_obj_multigrid%cycle, 'none', &
      'FAS cycle of the gas solver (ARES or MOSE) and FUSS together on the levels below the running one: '// &
      'none = grid sequencing only, v, w (hydra-AF and hydra-MF, steady runs, FUSS with integration-variables = '// &
      'cons, MOSE without chemistry; a run started without it cannot switch it on)', 'none, v, w', .false. )
    call reg%add( 'HYDRA-Multigrid', 'pre-iter', hydra_obj_multigrid%pre_iter, '2', &
      'FAS: coupled smoothing steps on a coarse level before its coarse-grid visit', '>= 0', .false. )
    call reg%add( 'HYDRA-Multigrid', 'post-iter', hydra_obj_multigrid%post_iter, '0', &
      'FAS: coupled smoothing steps on a coarse level after the coarse-grid correction', '>= 0', .false. )
    call reg%add( 'HYDRA-Multigrid', 'coarse-iter', hydra_obj_multigrid%coarse_iter, '1', &
      'FAS: coupled smoothing steps on the coarsest level of a cycle', '> 0', .false. )
    call reg%add( 'HYDRA-Multigrid', 'cycle-start', hydra_obj_multigrid%cycle_start, '0', &
      'FAS: iteration of the running level from which the cycle acts (0: from the first one)', '>= 0', .false. )

  end subroutine Register_Multigrid_Levels  


end module hydra_Read_Numerics