!> What the mass a condensed material loses becomes. ATLAS GPB writes, for each condensed phase,
!  INPUT/<prefix>coupling.txt: the reactions of its materials, at most one per material and process:
!    evaporation  the material -> its vapour
!    combustion   the material [+ gas species] -> gas species [+ a generated mass, born in an ICE family], and the
!                 oxidisers of the burning rate
!    carry        the material [+ gas species] -> gas species + the carried material, which stays on the drop
!    release      a carried material handed to the gas at burnout -> gas species [+ a generated mass]
!  This module reads the reactions a solver's materials use, its records, into one table per solver (chemIGLOO,
!  chemICE) and holds each material's enthalpy-datum offset. Built at setup, read-only after.
module hydraMI2_Chemistry
  use hydraMI2_MPI, only: MI2_Stop_All
  use iso_fortran_env, only: R8 => real64

  implicit none
  private

  public :: record_t, material_chem_t, solver_chem_t
  public :: chemIGLOO, chemICE, IS_IGLOO, IS_ICE, T_datum_ref
  public :: Load_Chemistry, Set_Datum_Offsets, Set_Product_Datum, Report_Chemistry, Gas_Of, Formation_Enthalpy
  public :: Warn_Heats

  integer,          parameter :: IS_IGLOO = 1, IS_ICE = 2
  character(len=5), parameter :: SOLVER(2) = ['IGLOO', 'ICE  ']

  !> Reference temperature of the datum offsets (FLINT standard state).
  real(R8), parameter :: T_datum_ref = 298.15_R8

  !> The format of the coupling file this module reads, and the longest word of it.
  integer, parameter :: FILE_FORMAT = 1, WORD = 64

  !> One record, a reaction of the coupling file: per kg of the material it consumes, nu(s) kg of gas species s (< 0
  !  consumed) and nuProduct kg of the condensed product (the carried material of a carry reaction, else a generated
  !  mass born in the ICE phase of prefix `phase`). evaporates: it is the material's evaporation. oxidiser(s): the
  !  weight of gas species s in the burning rate (0: none). h298 and hProduct: the formation-inclusive enthalpies at
  !  T_datum_ref of the material (a reaction that is not an evaporation) and of the product. dhProduct: the product's
  !  datum offset in the solver that receives it (set by the coupler).
  type :: record_t
    logical  :: on = .false., evaporates = .false., generates = .false.
    real(R8), allocatable :: nu(:), oxidiser(:)
    character(len=WORD)   :: product = ''
    character(len=WORD+1) :: phase = ''
    real(R8) :: nuProduct = 0._R8, hProduct = 0._R8, h298 = 0._R8, dhProduct = 0._R8
  end type record_t

  !> A material: the record of the process it runs, of what it carries, of its release as a carried material; dh its
  !  datum offset (its formation-inclusive enthalpy less the one its solver credits, at T_datum_ref); h298 that
  !  enthalpy, when a record of its own gives it (known).
  type :: material_chem_t
    character(len=WORD) :: name = ''
    type(record_t)      :: process, carry, release
    real(R8)          :: dh = 0._R8, h298 = 0._R8
    logical           :: known = .false.
  end type material_chem_t

  !> A solver's table, materials in the order of its phase file. active: some material hands the gas mass.
  type :: solver_chem_t
    logical :: active = .false.
    character(len=256) :: file = ''
    type(material_chem_t), allocatable :: mat(:)
  end type solver_chem_t

  type(solver_chem_t), protected, target :: chemIGLOO, chemICE

  character(len=*), parameter :: E_ = ' [ERROR] MI2: '

contains

  function Table ( which ) result(t)
    integer, intent(in)          :: which
    type(solver_chem_t), pointer :: t
    if (which == IS_IGLOO) then
      t => chemIGLOO
    else
      t => chemICE
    endif
  end function Table


  !> Read INPUT/<prefix>coupling.txt for solver which. Each material keeps the reactions it uses: its process
  !  (combustion if it burns, else evaporation if it evaporates), its carry when it carries a material, its release when
  !  a material carrying it hands it to the gas at burnout (released). Stops on a line it does not know, a value missing,
  !  repeated or out of range, a file of another gas phase or format, a material or species that is not there, a
  !  reaction that does not close the mass, and a reaction that is needed and missing.
  subroutine Load_Chemistry ( which, prefix, names, evaporates, burns, carries, released )
    use FLINT_Lib_Thermodynamic, only: ns, species_names
    use MOSE_Global_m,           only: MOSE_phase_prefix
    use hydraMI2_MPI,            only: Read_Text, Same_Text_All, Global_Any
    use iso_fortran_env,         only: int64
    integer,          intent(in) :: which
    character(len=*), intent(in) :: prefix, names(:)
    logical,          intent(in) :: evaporates(:), burns(:), carries(:), released(:)
    integer, parameter :: MAXW = 16
    character(len=11), parameter :: PROCESSES(4) = ['evaporation', 'combustion ', 'carry      ', 'release    ']
    type(solver_chem_t), pointer :: t
    type(record_t)        :: r
    character(len=1024)   :: line
    character(len=WORD)   :: w(MAXW)
    character(len=256)    :: fname
    integer, allocatable  :: seen(:,:)            ! the line of each material's reaction, per process (0: none)
    logical, allocatable  :: given(:)             ! the gas species that the reaction being read has a gas line for
    integer :: ios, m, nw, nline, nspecies, proc, p, q, e
    logical :: exists, hasFormat, hasGas
    integer(int64) :: h(3)
    character(len=:), allocatable :: body          ! the file's bytes, read once: the ranks compare them, then parse them

    t => Table(which)
    fname  = 'INPUT/'//trim(prefix)//'coupling.txt'
    t%file = fname
    if (allocated(t%mat)) deallocate(t%mat)
    allocate(t%mat(size(names)), seen(size(names), size(PROCESSES)), given(ns))
    seen = 0
    do m = 1, size(names)
      t%mat(m)%name = adjustl(names(m))
    enddo

    ! the file read once; every rank read the same bytes, or none could read it (else every rank stops here, naming
    ! it), before the parser's stops, which then parse those bytes on every rank alike
    call Read_Text( trim(fname), body, h )
    call Same_Text_All( trim(fname), h, absent=.true. )
    exists = h(1) >= 0
    if (.not. exists) then
      ! no rank could read it: a file that is there and cannot be read stops every rank
      inquire(file=fname, exist=exists)
      call Global_Any( exists )
      if (exists) call Bad_File('cannot be read')
      do m = 1, size(names)
        if (evaporates(m) .or. burns(m) .or. carries(m)) then
          write(*,'(A)') E_//trim(SOLVER(which))//' material '//trim(t%mat(m)%name)//' converts and '//trim(fname)// &
            ' is missing: run ATLAS GPB, which writes it'
          inquire(file='INPUT/'//trim(prefix)//'products.txt', exist=exists)
          if (exists) write(*,'(A)') '        INPUT/'//trim(prefix)//'products.txt is of an earlier ATLAS: '// &
            'the coupling file replaces it'
          call MI2_Stop_All ()
        endif
      enddo
      return
    endif

    hasFormat = .false.; hasGas = .false.
    nspecies = 0; nline = 0
    proc = 0                                      ! no reaction is being read
    ! the lines of body: a line ends at LF (a CR before it dropped), the last one also without it
    p = 1
    do while (p <= len(body))
      q = index(body(p:), new_line('a'))
      if (q == 0) then
        line = body(p:)
        p = len(body) + 1
      else
        e = p + q - 2
        if (e >= p) then
          if (body(e:e) == achar(13)) e = e - 1
        endif
        line = body(p:e)
        p = p + q
      endif
      nline = nline + 1
      if (len_trim(line) == len(line)) call Bad('is too long')
      call Split()
      if (nw == 0) cycle
      if (.not. hasFormat) then
        call Read_Format()
      elseif (trim(w(1)) == 'reaction') then
        call End_Reaction()
        call Open_Reaction()
      elseif (proc == 0) then
        select case (trim(w(1)))
        case ('gas');     call Read_Gas()
        case ('species'); call Read_Species()
        case default;     call Bad('"'//trim(w(1))//'" is not a line of the head: format, gas or species')
        end select
      else
        select case (trim(w(1)))
        case ('gas');       call Read_Term()
        case ('oxidiser');  call Read_Oxidiser()
        case ('generated'); call Read_Product( .true. )
        case ('carried');   call Read_Product( .false. )
        case default;       call Bad('"'//trim(w(1))//'" is not a line of a reaction: gas, oxidiser, generated or carried')
        end select
      endif
    enddo
    if (.not. hasFormat) call Bad_File('is empty')
    call End_Reaction()
    call Check_Head()

    do m = 1, size(names)
      if ((evaporates(m) .or. burns(m)) .and. .not. t%mat(m)%process%on) &
        call Missing(m, trim(merge('combustion ', 'evaporation', burns(m))))
      if (carries(m) .and. .not. t%mat(m)%carry%on) call Missing(m, 'carry')
      if (released(m) .and. .not. t%mat(m)%release%on) call Missing(m, 'release')
    enddo
    t%active = any(evaporates .or. burns .or. carries)

  contains

    !> The words of the line, w(1:nw), separated by blanks or tabs; none of a comment.
    subroutine Split ()
      integer :: i, i0
      nw = 0
      i  = 1
      do
        do while (i <= len_trim(line))
          if (.not. Is_Blank(line(i:i))) exit
          i = i + 1
        enddo
        if (i > len_trim(line)) return
        if (nw == 0 .and. line(i:i) == '#') return
        i0 = i
        do while (i <= len_trim(line))
          if (Is_Blank(line(i:i))) exit
          i = i + 1
        enddo
        if (nw == MAXW) call Bad('has too many words')
        if (i - i0 > WORD) call Bad('holds the word "'//line(i0:i-1)//'", which is too long')
        nw = nw + 1
        w(nw) = line(i0:i-1)
      enddo
    end subroutine Split

    !> A blank, a tab or the carriage return of a file written on Windows.
    pure logical function Is_Blank ( c )
      character(len=1), intent(in) :: c
      Is_Blank = c == ' ' .or. c == achar(9) .or. c == achar(13)
    end function Is_Blank

    !> Stops unless the line has n words.
    subroutine Words ( n, form )
      integer,          intent(in) :: n
      character(len=*), intent(in) :: form
      if (nw /= n) call Bad('does not read "'//form//'"')
    end subroutine Words

    !> The finite number a word gives. A word that is not one number is refused before the read, which would take
    !  "1,5" as 1 and "1/2" as 1.
    real(R8) function Number ( text ) result(x)
      use ieee_arithmetic, only: ieee_is_finite
      character(len=*), intent(in) :: text
      x = 0._R8
      ios = 1
      if (len_trim(text) > 0 .and. verify(trim(text), '0123456789+-.eEdD') == 0) read(text,*,iostat=ios) x
      if (ios == 0) then
        if (ieee_is_finite(x)) return
      endif
      call Bad('holds "'//trim(text)//'", which is not a number')
    end function Number

    !> The value of key=value among the words from the first-th on ('' when it is not there); a key that is not one
    !  of `known` (blank-separated) stops the run, as a key given twice.
    function Value_Of ( key, first, known ) result(v)
      character(len=*), intent(in) :: key, known
      integer,          intent(in) :: first
      character(len=WORD) :: v
      integer :: k, e, n
      v = ''
      n = 0
      do k = first, nw
        e = index(w(k), '=')
        if (e < 2) call Bad('holds "'//trim(w(k))//'", which does not read key=value')
        if (index(' '//known//' ', ' '//w(k)(:e-1)//' ') == 0) call Bad('holds the key "'//w(k)(:e-1)//'": not one of '//known)
        if (w(k)(:e-1) /= key) cycle
        n = n + 1
        v = w(k)(e+1:)
        if (len_trim(v) == 0) call Bad('gives no value to '//key)
      enddo
      if (n > 1) call Bad('gives '//key//' twice')
    end function Value_Of

    !> The value of a key that must be there.
    function Required ( key, first, known ) result(v)
      character(len=*), intent(in) :: key, known
      integer,          intent(in) :: first
      character(len=WORD) :: v
      v = Value_Of(key, first, known)
      if (len_trim(v) == 0) call Bad('has no '//key//'=')
    end function Required

    !> The output prefix of a phase name of the file ('-': a phase without a name).
    function Prefix_Of ( phase ) result(p)
      character(len=*), intent(in) :: phase
      character(len=WORD+1) :: p
      p = ''
      if (trim(phase) /= '-') p = trim(phase)//'-'
    end function Prefix_Of

    subroutine Read_Format ()
      character(len=4) :: num
      write(num,'(I0)') FILE_FORMAT
      if (nw /= 2 .or. trim(w(1)) /= 'format') call Bad('is the first one and does not read "format '//trim(num)//'"')
      if (trim(w(2)) /= trim(num)) call Bad('gives the format '//trim(w(2))//', and this hydra reads the format '//trim(num))
      hasFormat = .true.
    end subroutine Read_Format

    subroutine Read_Gas ()
      character(len=WORD) :: phase
      call Words(2, 'gas phase=<name>')
      if (hasGas) call Bad('is a second gas line before the reactions')
      phase = Required('phase', 2, 'phase')
      if (trim(Prefix_Of(phase)) /= trim(MOSE_phase_prefix)) &
        call Bad('names the gas phase "'//trim(phase)//'", and MOSE runs INPUT/'//trim(MOSE_phase_prefix)//'phase.txt')
      hasGas = .true.
    end subroutine Read_Gas

    !> The species are the gas's, all of them and in its order.
    subroutine Read_Species ()
      integer :: k
      if (nw < 2) call Bad('names no species')
      do k = 2, nw
        nspecies = nspecies + 1
        if (nspecies > ns) call Bad('names more species than the gas phase has: the file is of another gas')
        if (trim(adjustl(species_names(nspecies))) /= trim(w(k))) &
          call Bad('names the species '//trim(w(k))//' where the gas phase has '// &
                   trim(adjustl(species_names(nspecies)))//': the file is of another gas')
      enddo
    end subroutine Read_Species

    !> The gas phase the reactions are written for has been read whole.
    subroutine Check_Head ()
      if (.not. hasGas) call Bad_File('has no gas line before its reactions')
      if (nspecies /= ns) call Bad_File('names fewer species than the gas phase has: it is of another gas')
    end subroutine Check_Head

    !> A reaction line: the record is reset and its lines follow.
    subroutine Open_Reaction ()
      character(len=*), parameter :: FORM = 'reaction <material> <process> [h298=<J/kg>]'
      character(len=WORD) :: h
      integer :: k
      call Check_Head()
      if (nw < 3 .or. nw > 4) call Bad('does not read "'//FORM//'"')
      m = Material_Index(w(2))
      do k = 1, size(PROCESSES)
        if (trim(PROCESSES(k)) == trim(w(3))) proc = k
      enddo
      if (.not. any(PROCESSES == w(3))) call Bad('names the process "'//trim(w(3))//'"')
      if (seen(m, proc) > 0) call Bad('is a second '//trim(w(3))//' reaction of '//trim(w(2)))
      seen(m, proc) = nline
      r = record_t()
      allocate(r%nu(ns), r%oxidiser(ns), source=0._R8)
      given = .false.
      r%evaporates = trim(w(3)) == 'evaporation'
      h = Value_Of('h298', 4, 'h298')
      if (r%evaporates) then
        if (len_trim(h) > 0) call Bad('gives h298 to an evaporation, whose energy is the vapour''s and the latent heat')
      else
        if (len_trim(h) == 0) call Bad('has no h298=')
        r%h298 = Number(h)
      endif
    end subroutine Open_Reaction

    !> gas <species> <kg/kg>: what the reaction gives the gas, or takes from it.
    subroutine Read_Term ()
      integer :: is
      call Words(3, 'gas <species> <kg/kg>')
      is = Species_Index(w(2))
      if (given(is)) call Bad('is a second gas line of '//trim(w(2))//' in the reaction')
      given(is) = .true.
      r%nu(is)  = Number(w(3))
      if (r%nu(is) == 0._R8) call Bad('gives 0 kg of '//trim(w(2)))
    end subroutine Read_Term

    !> oxidiser <species> <weight>: what a gas species weighs in the burning rate (combustion, or carry: a material
    !  that keeps all it forms burns through its carry record alone).
    subroutine Read_Oxidiser ()
      integer :: is
      call Words(3, 'oxidiser <species> <weight>')
      if (all(trim(PROCESSES(proc)) /= ['combustion', 'carry     '])) &
        call Bad('is an oxidiser, which only a combustion or a carry reaction has')
      is = Species_Index(w(2))
      if (r%oxidiser(is) > 0._R8) call Bad('is a second oxidiser line of '//trim(w(2))//' in the reaction')
      r%oxidiser(is) = Number(w(3))
      if (.not. r%oxidiser(is) > 0._R8) call Bad('gives '//trim(w(2))//' a weight that is not positive')
    end subroutine Read_Oxidiser

    !> generated <material> <kg/kg> h298=<J/kg> phase=<name>, or carried <material> <kg/kg> h298=<J/kg>: the one
    !  condensed product of the reaction, born in ICE or kept on the drop.
    subroutine Read_Product ( generated )
      logical, intent(in) :: generated
      character(len=WORD) :: home
      if (len_trim(r%product) > 0) call Bad('is a second condensed product of the reaction')
      if (generated) then
        if (trim(PROCESSES(proc)) /= 'combustion' .and. trim(PROCESSES(proc)) /= 'release') &
          call Bad('generates a mass, which only a combustion or a release reaction does')
        home = Required('phase', 4, 'h298 phase')
        call Words(5, 'generated <material> <kg/kg> h298=<J/kg> phase=<name>')
        r%phase = Prefix_Of(home)
      else
        if (trim(PROCESSES(proc)) /= 'carry') call Bad('gives a carried material, which only a carry reaction does')
        call Words(4, 'carried <material> <kg/kg> h298=<J/kg>')
        if (Material_Index(w(2)) == m) call Bad('has '//trim(w(2))//' carry itself')
      endif
      r%generates = generated
      r%product   = w(2)
      r%nuProduct = Number(w(3))
      if (.not. r%nuProduct > 0._R8) call Bad('gives '//trim(w(2))//' a mass that is not positive')
      r%hProduct  = Number(Required('h298', 4, 'h298 phase'))
    end subroutine Read_Product

    !> The reaction that ends here, if any: complete, its mass closed; the material keeps it when it uses it.
    subroutine End_Reaction ()
      character(len=:), allocatable :: what
      if (proc == 0) return
      what = 'has a '//trim(PROCESSES(proc))//' reaction of '//trim(t%mat(m)%name)
      if (r%evaporates .and. count(given) /= 1) call Bad_File(what//' that does not give one gas species, its vapour')
      if (trim(PROCESSES(proc)) == 'carry' .and. len_trim(r%product) == 0) &
        call Bad_File(what//' without its carried line')
      if (abs(sum(r%nu) + r%nuProduct - 1._R8) > 1.e-8_R8) call Bad_File(what//' that does not close the mass')
      r%on = .true.
      select case (trim(PROCESSES(proc)))
      case ('evaporation'); if (evaporates(m) .and. .not. burns(m)) t%mat(m)%process = r
      case ('combustion');  if (burns(m))    t%mat(m)%process = r
      case ('carry');       if (carries(m))  t%mat(m)%carry   = r
      case ('release');     if (released(m)) t%mat(m)%release = r
      end select
      proc = 0
    end subroutine End_Reaction

    integer function Material_Index ( name )
      character(len=*), intent(in) :: name
      integer :: i
      Material_Index = 0
      do i = 1, size(names)
        if (trim(t%mat(i)%name) == trim(name)) Material_Index = i
      enddo
      if (Material_Index == 0) call Bad('names the material '//trim(name)//', which '//trim(SOLVER(which))// &
                                        ' does not have')
    end function Material_Index

    integer function Species_Index ( name )
      character(len=*), intent(in) :: name
      integer :: i
      Species_Index = 0
      do i = 1, ns
        if (trim(adjustl(species_names(i))) == trim(name)) Species_Index = i
      enddo
      if (Species_Index == 0) call Bad('names the gas species '//trim(name)//', which the gas phase does not have')
    end function Species_Index

    subroutine Missing ( mm, what )
      integer,          intent(in) :: mm
      character(len=*), intent(in) :: what
      write(*,'(A)') E_//trim(fname)//' has no '//what//' reaction for the '//trim(SOLVER(which))//' material '// &
        trim(t%mat(mm)%name)//', which needs one: give its reaction (particle-mechanism) or its vapour (psat-vapour) '// &
        'in its [GPB-Phase*] section and run ATLAS GPB again'
      call MI2_Stop_All ()
    end subroutine Missing

    !> Stops on the line being read.
    subroutine Bad ( what )
      character(len=*), intent(in) :: what
      character(len=12) :: num
      write(num,'(I0)') nline
      call Bad_File('line '//trim(num)//' '//what)
    end subroutine Bad

    subroutine Bad_File ( what )
      character(len=*), intent(in) :: what
      write(*,'(A)') E_//trim(fname)//' '//what//': run ATLAS GPB again'
      call MI2_Stop_All ()
    end subroutine Bad_File

  end subroutine Load_Chemistry


  !> The gas species that F kg of material through record rec makes (< 0 consumed), added to r(1:ns).
  pure subroutine Gas_Of ( rec, F, r )
    type(record_t), intent(in)    :: rec
    real(R8),       intent(in)    :: F
    real(R8),       intent(inout) :: r(:)
    if (F == 0._R8 .or. .not. rec%on) return
    r(1:size(rec%nu)) = r(1:size(rec%nu)) + rec%nu*F
  end subroutine Gas_Of


  !> Each material's datum offset in solver which, from href(m), the enthalpy its solver credits it at T_datum_ref on
  !  its own datum, and Lv(m) its latent heat there: an evaporation, the vapour's enthalpy less (href + Lv); another
  !  reaction, h298 - href. hcarried(m): the solver's enthalpy at T_datum_ref of the material m carries, for its
  !  offset. [MI2-Coupling] datum-correction = false sets every offset to 0 (diagnostic use only).
  subroutine Set_Datum_Offsets ( which, href, Lv, hcarried )
    use FLINT_Lib_Thermodynamic, only: H0i
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    integer,  intent(in) :: which
    real(R8), intent(in) :: href(:), Lv(:), hcarried(:)
    type(solver_chem_t), pointer :: t
    integer  :: m, s

    t => Table(which)
    do m = 1, size(t%mat)
      associate (c => t%mat(m))
      c%dh = 0._R8
      if (c%process%on) then
        if (c%process%evaporates) then
          c%dh = - href(m) - Lv(m)
          do s = 1, size(c%process%nu)
            c%dh = c%dh + c%process%nu(s)*H0i(s, T_datum_ref)
          enddo
        else
          c%dh = c%process%h298 - href(m)
        endif
      elseif (c%carry%on) then
        c%dh = c%carry%h298 - href(m)
      elseif (c%release%on) then
        c%dh = c%release%h298 - href(m)
      endif
      c%known = c%process%on .or. c%carry%on .or. c%release%on
      if (c%known) c%h298 = c%dh + href(m)
      if (c%carry%on) c%carry%dhProduct = c%carry%hProduct - hcarried(m)
      if (.not. hydra_MI2_obj%datum_correction) then
        c%dh = 0._R8
        c%carry%dhProduct = 0._R8
      endif
      end associate
    enddo

  end subroutine Set_Datum_Offsets


  !> Two warnings on the heats the datum offsets cannot fix, per material m of solver which, at Thot(m), where it
  !  converts (its boiling temperature; Beckstead: its T-ign), with href(m) and hhot(m) its solver's enthalpy at
  !  T_datum_ref and at Thot on the solver's own datum:
  !    an evaporating material whose latent heat is a constant (Lvconst): at Thot it differs from the one the heat
  !      capacities of the liquid and of the vapour give by (hhot - href) - SUM_s nu_s (h_s(Thot) - h_s(T_datum_ref))
  !    a Beckstead material (beck) whose q-comb differs by more than 5 % from the heat of its reaction at Thot:
  !      h298 + hhot - href - SUM_s nu_s h_s(Thot) - nuProduct hPhot, with hPhot(m) the formation-inclusive enthalpy of
  !      its condensed product at Thot (its process record's, else its carry record's)
  !  The energy the gas and the condensed phases hold together stays exact; its share between them does not.
  subroutine Warn_Heats ( which, Lvconst, beck, qcomb, Thot, href, hhot, hPhot )
    use FLINT_Lib_Thermodynamic, only: H0i
    integer,  intent(in) :: which
    logical,  intent(in) :: Lvconst(:), beck(:)
    real(R8), intent(in) :: qcomb(:), Thot(:), href(:), hhot(:), hPhot(:)
    type(solver_chem_t), pointer :: t
    real(R8) :: off, q
    integer  :: m, s

    t => Table(which)
    if (.not. allocated(t%mat)) return
    do m = 1, size(t%mat)
      associate (c => t%mat(m))
      if (c%process%on .and. c%process%evaporates .and. Lvconst(m)) then
        off = hhot(m) - href(m)
        do s = 1, size(c%process%nu)
          off = off - c%process%nu(s)*(H0i(s, Thot(m)) - H0i(s, T_datum_ref))
        enddo
        write(*,'(A,F8.2,A,ES11.3,A,F6.2,A)') ' [WARNING] MI2: '//trim(SOLVER(which))//' material '//trim(c%name)// &
          ': the latent heat is a constant: at ', Thot(m), ' K it differs by ', off, ' J/kg (', &
          100._R8*abs(off)/max(abs(hhot(m) - href(m)), abs(off), tiny(1._R8)), ' %) from the one the heat '// &
          'capacities of the liquid and of the vapour give. The energy the gas and the drops hold together is exact, '// &
          'its share between them is not: give the latent heat as the Lv column of the property table'
      endif
      if (beck(m) .and. qcomb(m) > 0._R8) then
        if (c%process%on) then
          q = Reaction_Heat(c%process)
        elseif (c%carry%on) then
          q = Reaction_Heat(c%carry)
        else
          cycle
        endif
        if (abs(qcomb(m) - q) > 0.05_R8*abs(q)) &
          write(*,'(A,ES12.5,A,ES12.5,A,F8.2,A)') ' [WARNING] MI2: '//trim(SOLVER(which))//' material '// &
            trim(c%name)//': q-comb = ', qcomb(m), ' differs from it by more than 5 %: the heat of its reaction is ', &
            q, ' J/kg at ', Thot(m), ' K (T-ign). Beckstead keeps beta-part of q-comb on the drop: the energy the '// &
            'gas and the drops hold together is exact, its share between them follows q-comb'
      endif
      end associate
    enddo

  contains

    real(R8) function Reaction_Heat ( rec )
      type(record_t), intent(in) :: rec
      integer :: k
      Reaction_Heat = rec%h298 + hhot(m) - href(m) - rec%nuProduct*hPhot(m)
      do k = 1, size(rec%nu)
        Reaction_Heat = Reaction_Heat - rec%nu(k)*H0i(k, Thot(m))
      enddo
    end function Reaction_Heat

  end subroutine Warn_Heats


  !> The datum offset dh of the generated mass of material m's process record (release: of its release record), in
  !  the ICE family that receives it. datum-correction = false keeps 0.
  subroutine Set_Product_Datum ( which, m, release, dh )
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    integer,  intent(in) :: which, m
    logical,  intent(in) :: release
    real(R8), intent(in) :: dh
    type(solver_chem_t), pointer :: t

    t => Table(which)
    if (.not. hydra_MI2_obj%datum_correction) return
    if (release) then
      t%mat(m)%release%dhProduct = dh
    else
      t%mat(m)%process%dhProduct = dh
    endif

  end subroutine Set_Product_Datum


  !> The formation-inclusive enthalpy at T_datum_ref of the material called name [J/kg], from either solver's table: a
  !  record of its own, else a record whose product it is. False when no record gives it.
  logical function Formation_Enthalpy ( name, h ) result(known)
    character(len=*), intent(in)  :: name
    real(R8),         intent(out) :: h
    type(solver_chem_t), pointer :: t
    integer :: w, m

    known = .false.
    h = 0._R8
    do w = IS_IGLOO, IS_ICE
      t => Table(w)
      if (.not. allocated(t%mat)) cycle
      do m = 1, size(t%mat)
        if (trim(t%mat(m)%name) == trim(name) .and. t%mat(m)%known) then
          h = t%mat(m)%h298; known = .true.; return
        endif
      enddo
    enddo
    do w = IS_IGLOO, IS_ICE
      t => Table(w)
      if (.not. allocated(t%mat)) cycle
      do m = 1, size(t%mat)
        if (Product_Is(t%mat(m)%process) .or. Product_Is(t%mat(m)%carry) .or. Product_Is(t%mat(m)%release)) return
      enddo
    enddo

  contains

    logical function Product_Is ( rec )
      type(record_t), intent(in) :: rec
      Product_Is = rec%on .and. trim(rec%product) == trim(name)
      if (Product_Is) then
        h = rec%hProduct; known = .true.
      endif
    end function Product_Is

  end function Formation_Enthalpy


  !> Echo, per material that converts, the gas species of its records and its datum offset.
  subroutine Report_Chemistry ( which )
    use FLINT_Lib_Thermodynamic, only: species_names
    use hydraMI2_Config_Types_m, only: hydra_MI2_obj
    integer, intent(in) :: which
    type(solver_chem_t), pointer :: t
    integer :: m

    t => Table(which)
    if (.not. allocated(t%mat)) return
    if (.not. any(t%mat(:)%process%on .or. t%mat(:)%carry%on)) return
    write(*,'(A)') ' [MI2] '//trim(SOLVER(which))//' material -> gas species, per kg of material ('//trim(t%file)//')'
    do m = 1, size(t%mat)
      call Echo(t%mat(m)%process, 'process')
      call Echo(t%mat(m)%carry,   'carry  ')
      call Echo(t%mat(m)%release, 'release')
      if (t%mat(m)%process%on .or. t%mat(m)%carry%on) &
        write(*,'(A,ES15.7,A)') '       datum offset ', t%mat(m)%dh, ' J/kg'
    enddo
    if (.not. hydra_MI2_obj%datum_correction) write(*,'(A)') ' [WARNING] MI2: datum-correction = false: every offset '// &
      'is 0 and the gas receives the energy on the condensed solvers'' datums, which is wrong. Diagnostic use only'

  contains

    subroutine Echo ( rec, what )
      type(record_t),   intent(in) :: rec
      character(len=*), intent(in) :: what
      integer :: s
      character(len=1024) :: buf
      if (.not. rec%on) return
      buf = ''
      do s = 1, size(rec%nu)
        if (rec%nu(s) == 0._R8) cycle
        write(buf,'(A,1X,A,ES12.4)') trim(buf), trim(adjustl(species_names(s))), rec%nu(s)
      enddo
      if (len_trim(rec%product) > 0) &
        write(buf,'(A,A,ES12.4,A)') trim(buf)//' | ', trim(rec%product), rec%nuProduct, &
          Where_To(rec)
      write(*,'(A)') '   - '//trim(t%mat(m)%name)//' '//what//':'//trim(buf)
    end subroutine Echo

    !> Where the condensed product of rec goes.
    function Where_To ( rec ) result(text)
      type(record_t), intent(in) :: rec
      character(len=:), allocatable :: text
      text = ' (carried)'
      if (rec%generates) text = ' (born in ICE)'
    end function Where_To

  end subroutine Report_Chemistry

end module hydraMI2_Chemistry
