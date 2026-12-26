module hydra_Read_Ablation
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private
  public :: Register_Ablation


contains


  !> [HYDRA-Ablation]: hydra's inputs of the coupled ablating wall, a FUSS face of type 307
  !> coupled to a MOSE 103 face that blows the solid's pyrolysis gas (hydra-MF,
  !> hydraMF_Lib_Ablation). Unused without a 307 face.
  subroutine Register_Ablation()
    use hydra_Input_Registry
    use hydra_Config_Types_m, only: hydra_obj_ablation
    implicit none
    ! Local
    character(len=:), allocatable :: section

    hydra_obj_ablation%warning_message = 'none'
    hydra_obj_ablation%error_message   = 'none'
    hydra_obj_ablation%description     = 'none'

    section = 'HYDRA-Ablation'

    call reg%add( section, 'wall-file', hydra_obj_ablation%wall_file, 'none', &
                  'Per-face recovery enthalpy h_r [J/kg, in the datum of the FUSS B'' tables] and radiative flux '// &
                  'q_rad [W/m2] of the coupled ablating walls (FUSS 307): INPUT/<file>, one row "b i j k f h_r q_rad" '// &
                  'per 307 face, FUSS face indices, optionally followed by the face''s edge-gas mass fractions '// &
                  'y_1 .. y_nsc (on every row or none; made by tools/hr_producer.py); required with a 307 face', &
                  '', .false. )
    call reg%add( section, 'edge-gas', hydra_obj_ablation%edge_gas, 'none', &
                  'Mass fractions of the boundary-layer edge gas, one per MOSE species in phase.txt order, '// &
                  'blank-separated: its enthalpy at T_w is h_ew in rho_e u_e C_H = q_w / (h_r - h_ew); '// &
                  'none = the only species of a one-species gas; not with the y columns of wall-file', '', .false. )
    call reg%add( section, 'enthalpy-datum', hydra_obj_ablation%enthalpy_datum, '0.0', &
                  'h(FUSS B'' tables) - h(MOSE thermo.dat) of the edge gas [J/kg], added to MOSE''s h_ew so that '// &
                  'h_r - h_ew is taken in the datum of h_r', '', .false. )
    call reg%add( section, 'report-diter', hydra_obj_ablation%report_diter, '1', &
                  'Coupled ablating wall (307) report frequency: the largest relative change per coupling step '// &
                  'of T_w and of rho_e u_e C_H, and the mass and energy the 307 faces and their partners '// &
                  'exchange (0 = off)', '>= 0', .false. )
    call reg%add( section, 'energy-mismatch-max', hydra_obj_ablation%energy_mismatch_max, 'none', &
                  'Largest accepted |h_g(FUSS gas table, p_w, T) - h_MOSE(T, [MOSE-Coupled-Wall] pyrolysis-gas) - '// &
                  'enthalpy-datum| [J/kg] over the temperatures both tables cover, checked at setup: the enthalpy '// &
                  'the pyrolysis gas leaves the solid with against the one MOSE blows it in with; none = report only', &
                  '', .false. )
    call reg%add( section, 'env-dump', hydra_obj_ablation%env_dump, 'none', &
                  'OUTPUT/<file>: the exchange values hydra hands FUSS (p_w, rho_e u_e C_H, h_r, q_rad) at every '// &
                  'FUSS step, one block "// face b i j k f" of rows "t p_w rhoeUeCH h_r q_rad" per 307 face: a '// &
                  '[FUSS-Ablation] coupled-env-file for a standalone FUSS replay; when MOSE and FUSS advance stage '// &
                  'by stage, rows "n k dt p_w rhoeUeCH h_r q_rad" of every step (k = 0: handed before the step, '// &
                  'k >= 1: the last handed for each stage) for FUSS''s test/unit/shared_step_check replay; '// &
                  'none = not written', '', .false. )
    call reg%add( section, 'handover-dump', hydra_obj_ablation%handover_dump, 'none', &
                  'OUTPUT/<file>: when MOSE and FUSS advance stage by stage, at every stage of every step and per '// &
                  '307 face, the T_w and mdot FUSS''s stage gave (rows "F n k i T_w mdot", read right after it) and '// &
                  'those MOSE''s stage blows with (rows "G n k i T_w mdot", read right before it), 17 significant '// &
                  'digits; test/coupled-307/check.py (g) requires them equal; no file on the per-solver path; '// &
                  'refused without a 307 face; none = not written', '', .false. )
    call reg%add( section, 'wall-pressure-file', hydra_obj_ablation%wall_pressure_file, 'none', &
                  'INPUT/<file>: the wall pressure p_w [Pa] hydra hands FUSS on the coupled ablating walls (307) '// &
                  'instead of MOSE''s, fixed in time: one row "b i j k f p_w" per 307 face, FUSS face indices '// &
                  '(made by tools/hr_producer.py produce --pw-file from the adiabatic run); read at setup; none = '// &
                  'MOSE''s p_w of the coupling step', '', .false. )
    call reg%add( section, 'coefficient-relaxation', hydra_obj_ablation%coefficient_relaxation, '1.0', &
                  'Under-relaxation omega, one number 0 < omega <= 1, of the rho_e u_e C_H hydra hands FUSS: from the second '// &
                  'coupling step on, C = C_last + omega (C_MOSE - C_last) on a face whose C_MOSE is not held; '// &
                  'read at setup; 1 = MOSE''s C as it is; below 1 only when the coupling is not time-accurate '// &
                  '([HYDRA-Parameters] time-accurate = false: MOSE steady between the exchanges), refused otherwise', '', &
                  .false. )
    call reg%add( section, 'stage-iterations', hydra_obj_ablation%stage_iterations, '30', &
                  'When MOSE and FUSS advance stage by stage (time-accurate, the same RK2 or RK3): at most that many '// &
                  're-solves per stage of the coupled ablating walls'' (FUSS 307) surface energy balances, until each '// &
                  'face''s rho_e u_e C_H is taken at the wall temperature FUSS computes with it (a secant per face, to '// &
                  '[FUSS-Ablation] seb-tol); 0 = one exchange per stage, which can oscillate from stage to stage where the '// &
                  'coupling is stiff, with nothing to damp it; read at setup', '', .false. )

  end subroutine Register_Ablation


end module hydra_Read_Ablation
