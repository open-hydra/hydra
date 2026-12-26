module hydra_Read_Ini
  
  implicit none

contains

  subroutine Read_Inifile()
    use Finer,                only: file_ini
    use hydra_Read_Sim_Param, only: Register_Sim_Param
    use hydra_Read_IO,        only: Register_IO_Fields
    use hydra_Read_Numerics,  only: Register_Numerics
    use hydra_Read_Ablation,  only: Register_Ablation
    use hydra_Backend_INI,    only: Load_Ini, Scan_Ini
    use hydra_Input_Registry
    implicit none
    ! Local
    type(file_ini) :: fini
    integer :: nmgl


    ! Load input.ini
    call fini%load(filename='input.ini')

    ! [HYDRA-IO] sol-dcoupling, sol-diter, sol-dtime are hydra-MI2's: refused here, not ignored
    if ( fini%index(section_name='HYDRA-IO', option_name='sol-dcoupling') > 0 .or. &
         fini%index(section_name='HYDRA-IO', option_name='sol-diter') > 0 .or.     &
         fini%index(section_name='HYDRA-IO', option_name='sol-dtime') > 0 ) then
      write(*,'(A)') '[ERROR] [HYDRA-IO] sol-dcoupling, sol-diter and sol-dtime are keys of hydra-MI2: remove them.'
      error stop 1
    endif

    ! Scan input.ini for unknown number of probes and multigrid levels
    call Scan_Ini(fini, nmgl)

    ! Build registry entries
    call Register_Sim_Param()
    call Register_IO_Fields()
    call Register_Numerics(nmgl)
    call Register_Ablation()

    ! Registry is built, now load the values from the ini file
    call Load_Ini(fini)

  end subroutine Read_Inifile


  subroutine Read_Inifile_Runtime()
    use Finer,               only: file_ini
    use hydra_Backend_INI,    only: Load_Ini
    use hydra_Input_Registry
    implicit none
    ! Local
    type(file_ini) :: fini
    character(len=1024) :: out

    ! Load input.ini
    call fini%load(filename='input.ini')

    ! Registry is built, now load the values from the ini file
    call Load_Ini(fini)

    ! Validate registry
    out = Validate_Registry()

  end subroutine Read_Inifile_Runtime


end module hydra_Read_Ini