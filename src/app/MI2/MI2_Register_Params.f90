module hydraMI2_Read_Params

  implicit none
  private
  public :: Register_MI2_Params

contains

  !> Register the MI2-only keys: the schedule under [HYDRA-Parameters] and the switches under
  !  [MI2-Coupling]. All optional, an absent ICE-iter or IGLOO-coupling disables that solver. The arrays must already
  !  be sized by Scan_Ini_MI2.
  subroutine Register_MI2_Params()
    use hydra_Input_Registry
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    implicit none
    character(len=:), allocatable :: section

    section = 'HYDRA-Parameters'

    call reg%add(section,'ICE-iter', hydra_MI2_obj%ICE_iter, '0', &
                 'Number of ICE iterations per coupling iteration (absent => ICE disabled)', &
                 'integer array', .false. )

    call reg%add(section,'IGLOO-coupling', hydra_MI2_obj%IGLOO_coupling_str, 'none', &
                 'IGLOO coupling per cycle: none, sources (source coupling) or euler (Eulerian coupling) '// &
                 '(absent => IGLOO disabled)', '', .false. )

    call reg%add(section,'relaxation', hydra_MI2_obj%relaxation, '.false.', &
                 'Under-relax the IGLOO->MOSE source term', 'logical', .false. )

    call reg%add(section,'relaxation-coeff', hydra_MI2_obj%relCoeff_raw, '0.5', &
                 'Under-relaxation coefficient: one value, or one per coupling cycle', &
                 'real array', .false. )

    section = 'MI2-Coupling'

    call reg%add(section,'report', hydra_MI2_obj%report, '.false.', &
                 'Print, at every coupling step, what the coupler hands the gas ([MI2-report] lines)', &
                 'logical', .false. )

    call reg%add(section,'datum-correction', hydra_MI2_obj%datum_correction, '.true.', &
                 'Apply the enthalpy-datum offsets to the mass a condensed solver hands the gas '// &
                 '(false: diagnostic use only)', 'logical', .false. )

    call reg%add(section,'shortage-limit', hydra_MI2_obj%shortage_limit, '0.01', &
                 'The largest share of a gas species a reaction consumes that a cell may lack before the run stops. '// &
                 'Short of it, the reaction is scaled down: the gas receives no product of what it did not hold. '// &
                 '0 stops at the first shortage, 1 never stops', '>= 0', .false. )

    section = 'HYDRA-IO'

    call reg%add(section,'sol-dcoupling', hydra_MI2_obj%sol_dcoupling, '1000000000', &
                 'Coupling steps of the run, counted over its cycles, between the outputs MOSE, IGLOO and ICE '// &
                 'write together, in the cycles that do not share their steps', '> 0', .false. )

    call reg%add(section,'sol-diter', hydra_MI2_obj%sol_diter, '1000000000', &
                 'MOSE iterations between the outputs MOSE and ICE write together in the shared steps', '> 0', .false. )

    call reg%add(section,'sol-dtime', hydra_MI2_obj%sol_dtime, '1e30', &
                 'MOSE physical time between the outputs MOSE and ICE write together in the shared steps', '> 0', &
                 .false. )

  end subroutine Register_MI2_Params

end module hydraMI2_Read_Params
