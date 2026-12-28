!> What each condensed material reads of the gas around its drops, from MOSE's species:
!    evaporation           the mass fraction of its vapour, the gas species of its evaporation record
!    combustion = Beckstead the effective oxidiser mole fraction X = sum_s w_s X_s, the weights w_s of the oxidiser
!                          lines of its reaction (the coupling file); the drops burn at K-burn X
!  A gas of one species holds no composition: evaporation takes it as dry and Beckstead as pure oxidiser, as a solver
!  alone does. ICE receives each cell's value before each step (Set_ICE_Fractions); IGLOO receives the weights once and
!  reads the species of its gas blocks (IGLOO_Mod_Exchange's set_gas_fraction).
!  Set up after the chemistry tables, where the checks of the burning models are: a Beckstead material in a gas of
!  several species needs oxidiser lines, and combustion = direct turns the material into one gas species and consumes
!  none.
module hydraMI2_Fractions
  use hydraMI2_MPI, only: MI2_Stop_All, is_local_block
  use iso_fortran_env, only: R8 => real64

  implicit none
  private

  public :: Setup_Fractions_ICE, Setup_Fractions_IGLOO, Set_ICE_Fractions, Gas_Fraction, fraction_t

  integer, parameter :: F_NONE = 0, F_VAPOUR = 1, F_OXIDISER = 2

  !> What a material reads: nothing (F_NONE), the mass fraction of species `vapour`, or sum_s w_s X_s.
  type :: fraction_t
    integer :: kind = F_NONE
    integer :: vapour = 0
    real(R8), allocatable :: w(:)
  end type fraction_t

  type(fraction_t), allocatable :: fracICE(:)

  character(len=*), parameter :: E_ = ' [ERROR] MI2: '

contains

  !> The fraction f reads in a gas of species densities rhoi (> 0 somewhere); 0 for F_NONE.
  pure real(R8) function Gas_Fraction ( f, rhoi ) result(x)
    use FLINT_Lib_Thermodynamic, only: wm_tab
    type(fraction_t), intent(in) :: f
    real(R8),         intent(in) :: rhoi(:)
    real(R8) :: rho, n

    x = 0._R8
    select case (f%kind)
    case (F_VAPOUR)
      rho = sum(max(rhoi, 0._R8))
      if (rho > 0._R8) x = max(rhoi(f%vapour), 0._R8)/rho
    case (F_OXIDISER)
      n = sum(max(rhoi, 0._R8)/wm_tab(1:size(rhoi)))
      if (n > 0._R8) x = sum(f%w*max(rhoi, 0._R8)/wm_tab(1:size(rhoi)))/n
    end select
    x = min(max(x, 0._R8), 1._R8)

  end function Gas_Fraction


  !> ICE's materials: what each reads, from its record and its models; the checks of the burning models.
  subroutine Setup_Fractions_ICE ()
    use ICE_Config_Types_m, only: ICE_condensed => obj_condensed, COMB_BECKSTEAD, COMB_DIRECT
    use hydraMI2_Chemistry, only: chemICE
    implicit none
    integer :: m

    if (allocated(fracICE)) deallocate(fracICE)
    allocate(fracICE(size(ICE_condensed)))
    do m = 1, size(ICE_condensed)
      fracICE(m) = What_It_Reads( 'ICE', ICE_condensed(m)%name, ICE_condensed(m)%evapSelect > 0, &
                                  ICE_condensed(m)%combSelect == COMB_BECKSTEAD,                     &
                                  ICE_condensed(m)%combSelect == COMB_DIRECT, chemICE%mat(m)%process,  &
                                  chemICE%mat(m)%process )
    enddo

  end subroutine Setup_Fractions_ICE


  !> IGLOO's materials: what each reads, handed to IGLOO as the weights of its species; the same checks. A carrying
  !  material burns through its carry record too: its oxidisers are the combustion record's, else the carry record's
  !  (a material that keeps all it forms has no combustion record).
  subroutine Setup_Fractions_IGLOO ( IGLOO )
    use MOSE_Global_m,           only: nsc
    use FLINT_Lib_Thermodynamic, only: wm_tab
    use IGLOO_module,            only: obj_IGLOO
    use IGLOO_Lib_Evaporation,   only: COMB_BECKSTEAD, COMB_DIRECT
    use IGLOO_Mod_Exchange,      only: set_gas_fraction
    use hydraMI2_Chemistry,      only: chemIGLOO
    implicit none
    type(obj_IGLOO), intent(in) :: IGLOO
    type(fraction_t) :: f
    real(R8) :: a(nsc), b(nsc)
    character(len=:), allocatable :: why
    integer :: m

    do m = 1, size(IGLOO%material)
      associate ( mat => IGLOO%material(m), c => chemIGLOO%mat(m) )
      if (mat%ngroups == 0) cycle
      if (c%process%on .or. .not. c%carry%on) then
        f = What_It_Reads( 'IGLOO', mat%matName, mat%evapSelect > 0, mat%combSelect == COMB_BECKSTEAD, &
                           mat%combSelect == COMB_DIRECT, c%process, c%process )
      else
        f = What_It_Reads( 'IGLOO', mat%matName, mat%evapSelect > 0, mat%combSelect == COMB_BECKSTEAD, &
                           mat%combSelect == COMB_DIRECT, c%process, c%carry )
      endif
      select case (f%kind)
      case (F_VAPOUR)
        a = 0._R8; a(f%vapour) = 1._R8; b = 1._R8
      case (F_OXIDISER)
        a = f%w/wm_tab(1:nsc); b = 1._R8/wm_tab(1:nsc)
      case default
        cycle
      end select
      call set_gas_fraction( IGLOO, m, a, b, why )
      if (len(why) > 0) then
        write(*,'(A)') E_//'IGLOO material '//trim(mat%matName)//': the gas around its parcels: '//why
        call MI2_Stop_All ()
      endif
      end associate
    enddo

  end subroutine Setup_Fractions_IGLOO


  !> Each cell's fraction of every ICE material that reads one, from MOSE's species. Opens its own parallel region.
  subroutine Set_ICE_Fractions ( MOSE_domain, ICE_domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Global_m,         only: nsc
    use ICE_Advanced_Types_m,  only: ICE_domain_type
    use ICE_Mod_Exchange,      only: set_gas_fraction
    implicit none
    type(MOSE_domain_type), intent(in)    :: MOSE_domain
    type(ICE_domain_type),  intent(inout) :: ICE_domain
    integer :: b, i, j, k, m

    if (.not. allocated(fracICE)) return
    if (all(fracICE(:)%kind == F_NONE)) return
    do b = 1, size(MOSE_domain%blk)
      if (.not. is_local_block(b)) cycle
      !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(SHARED) PRIVATE(i,j,k,m)
      do k = 1, MOSE_domain%blk(b)%dim(3)
      do j = 1, MOSE_domain%blk(b)%dim(2)
      do i = 1, MOSE_domain%blk(b)%dim(1)
        do m = 1, size(fracICE)
          if (fracICE(m)%kind == F_NONE) cycle
          call set_gas_fraction( ICE_domain%blk(b), m, i, j, k, &
                                 Gas_Fraction( fracICE(m), MOSE_domain%blk(b)%P(1:nsc,i,j,k) ) )
        enddo
      enddo ; enddo ; enddo
      !$OMP END PARALLEL DO
    enddo

  end subroutine Set_ICE_Fractions


  !> What material `name` of `solver` reads of the gas, from its models (it evaporates; it burns on Beckstead; it burns
  !  directly) and its records: rec, its process; ox, the record whose oxidiser lines set its burning rate. Stops on a
  !  model the records cannot serve.
  function What_It_Reads ( solver, name, evaporates, beckstead, direct, rec, ox ) result(f)
    use MOSE_Global_m,           only: nsc
    use FLINT_Lib_Thermodynamic, only: species_names
    use hydraMI2_Chemistry,      only: record_t
    implicit none
    character(len=*), intent(in) :: solver, name
    logical,          intent(in) :: evaporates, beckstead, direct
    type(record_t),   intent(in) :: rec, ox
    type(fraction_t) :: f
    character(len=:), allocatable :: who

    who = solver//' material '//trim(adjustl(name))
    f%kind = F_NONE
    if (evaporates .and. rec%on .and. rec%evaporates) then
      f%vapour = findloc(rec%nu > 0._R8, .true., 1)
      if (nsc == 1) then
        write(*,'(A)') ' [MI2] '//who//' evaporates into a gas of one species ('// &
          trim(adjustl(species_names(1)))//'): the gas holds no composition, the drops see it dry'
      else
        f%kind = F_VAPOUR
        write(*,'(A)') ' [MI2] '//who//' evaporates into the gas''s '//trim(adjustl(species_names(f%vapour)))// &
          ': the drops see its local mass fraction'
      endif
    elseif (beckstead) then
      if (allocated(ox%oxidiser)) then
        if (any(ox%oxidiser > 0._R8)) then
          f%kind = F_OXIDISER
          f%w = ox%oxidiser
          write(*,'(A)') ' [MI2] '//who//' burns on Beckstead at K-burn X, X = '//Weights(ox%oxidiser)// &
            ' of the local gas'
          return
        endif
      endif
      if (nsc > 1) then
        write(*,'(A)') E_//who//' burns on Beckstead in a gas of several species and its reaction names no '// &
          'oxidiser: the burning rate needs the oxidiser of the gas. Give the reaction oxidisers: {<species>: '// &
          '<weight>} and run ATLAS GPB again'
        call MI2_Stop_All ()
      endif
      write(*,'(A)') ' [MI2] '//who//' burns on Beckstead in a gas of one species ('// &
        trim(adjustl(species_names(1)))//'): the gas holds no composition, X = 1'
    elseif (direct) then
      if (.not. rec%on) return
      if (count(rec%nu /= 0._R8) /= 1 .or. any(rec%nu < 0._R8) .or. len_trim(rec%product) > 0) then
        write(*,'(A)') E_//who//' burns with combustion = direct, whose drops become one gas species: its reaction '// &
          'must make one gas species and consume none, and make no condensed product. Use Beckstead for a '// &
          'reaction with an oxidiser'
        call MI2_Stop_All ()
      endif
    endif

  contains

    !> 'w1 X(s1) + w2 X(s2) ...'
    function Weights ( w ) result(text)
      real(R8), intent(in) :: w(:)
      character(len=:), allocatable :: text
      character(len=32) :: num
      integer :: s
      text = ''
      do s = 1, size(w)
        if (.not. w(s) > 0._R8) cycle
        !> a fixed width: G0 and F0 leave the leading zero to the compiler (ifx writes .6000)
        if (w(s) >= 1.e-3_R8 .and. w(s) < 1.e6_R8) then; write(num,'(F12.4)') w(s)
        else;                                              write(num,'(ES11.4)') w(s); endif
        if (len(text) > 0) text = text//' + '
        text = text//trim(adjustl(num))//' X('//trim(adjustl(species_names(s)))//')'
      enddo
    end function Weights

  end function What_It_Reads

end module hydraMI2_Fractions
