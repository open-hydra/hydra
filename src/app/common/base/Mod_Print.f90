!> The prints of the hydra drivers (MF, AF, MI2), in the layout of the solvers' own set-up: sections between rules,
!  one item per line, its label in a column and its value from column 35, notes tagged with the application.
!
!   =========================================================================================
!   Coupling
!   =========================================================================================
!     Coupling steps                 200
!     Time                           MOSE and ICE together, stage by stage (RK3)
!   =========================================================================================
!
!  Markers of the run (a cycle, an output) are one line, padded with '-' to the rule's width:
!
!   --- Cycle 1 of 2: 50 coupling steps -----------------------------------------------------
!
!  Nothing here knows MPI: a caller on several ranks prints from its root.
module hydra_Mod_Print
  implicit none
  private
  public :: Print_Header, Print_Section, Print_Group, Print_Item, Print_More, Print_Close, Print_Marker, Print_Note, &
            Execution_Text, Print_Game_Over

  integer, parameter :: WIDTH = 89                          !> the solvers' rule
  character(len=*), parameter :: RULE = ' '//repeat('=', WIDTH)
  !> the application's tag of a note, ' [MI2] ...' ('hydra' before Print_Header)
  character(len=8), save :: tag = 'hydra'

contains

  !> The first lines of a run: the application, what it couples, the commits it is built from, how it runs.
  !  app: 'MF', 'AF' or 'MI2'; couples: one line; built: 'name version' of each repository; execution: Execution_Text
  subroutine Print_Header ( app, couples, built, execution )
    character(len=*), intent(in) :: app, couples, built(:), execution
    integer :: i

    tag = app
    write(*,*)
    write(*,'(A)') RULE
    write(*,'(A)') ' hydra-'//app//'  |  '//couples
    write(*,'(A)') RULE
    do i = 1, size(built)
      if (i == 1) then
        call Print_Item('Built from', trim(built(i)))
      else
        call Print_More(trim(built(i)))
      endif
    enddo
    call Print_Item('Execution', execution)
    call Print_Close()

  end subroutine Print_Header


  !> How the run executes: serial, OpenMP threads, MPI ranks.
  function Execution_Text ( nthreads, nranks ) result( text )
    integer, intent(in) :: nthreads, nranks
    character(len=:), allocatable :: text
    character(len=16) :: a, b

    write(a,'(I0)') nthreads
    write(b,'(I0)') nranks
    if (nranks > 1) then
      text = 'MPI, '//trim(b)//' ranks of '//trim(a)//' OpenMP thread'//merge('s', ' ', nthreads > 1)
    elseif (nthreads > 1) then
      text = 'OpenMP, '//trim(a)//' threads'
    else
      text = 'serial'
    endif
    text = trim(text)

  end function Execution_Text


  !> A section's title between rules.
  subroutine Print_Section ( title )
    character(len=*), intent(in) :: title

    write(*,*)
    write(*,'(A)') RULE
    write(*,'(A)') ' '//title
    write(*,'(A)') RULE

  end subroutine Print_Section


  !> A group of items within a section (a blank line before it but for the first).
  subroutine Print_Group ( title, first )
    character(len=*), intent(in) :: title
    logical, optional, intent(in) :: first

    if (.not. present(first)) then
      write(*,*)
    elseif (.not. first) then
      write(*,*)
    endif
    write(*,'(A)') ' '//title

  end subroutine Print_Group


  !> One item: the label, its value from column 35.
  subroutine Print_Item ( label, value )
    character(len=*), intent(in) :: label, value

    write(*,'(A,T35,A)') '   '//label, value

  end subroutine Print_Item


  !> A further line of the item above.
  subroutine Print_More ( value )
    character(len=*), intent(in) :: value

    write(*,'(T35,A)') value

  end subroutine Print_More


  !> The rule that ends a section.
  subroutine Print_Close ()

    write(*,'(A)') RULE

  end subroutine Print_Close


  !> A marker of the run, one line.
  subroutine Print_Marker ( text )
    character(len=*), intent(in) :: text
    integer :: n

    n = max(3, WIDTH - 5 - len(text))
    write(*,*)
    write(*,'(A)') ' --- '//text//' '//repeat('-', n)

  end subroutine Print_Marker


  !> A note of the coupler: ' [<app>] text'.
  subroutine Print_Note ( text )
    character(len=*), intent(in) :: text

    write(*,'(A)') ' ['//trim(tag)//'] '//text

  end subroutine Print_Note


  !> The run's last line.
  subroutine Print_Game_Over ()

    write(*,*)
    write(*,'(A)') ' GAME OVER'
    write(*,*)

  end subroutine Print_Game_Over

end module hydra_Mod_Print
