program hot_channel

!   Used modules
    use mp2_solver, only: run_hot_channel

!   All variables must be declared
    implicit none

!   Variables
    character(1024) :: case_path, prefix, overrides             !   Base case, output prefix and optional overrides

! ***************************************************************************************

!   Command line: base case, output prefix and optional overrides
    if (command_argument_count()<2 .or. command_argument_count()>3) &
        error stop 'Usage: hot_channel case.nml output_prefix [overrides.nml]'
    call argument(1,case_path)
    call argument(2,prefix)
    overrides = ''
    if (command_argument_count()==3) call argument(3,overrides)
    call run_hot_channel(trim(case_path),trim(prefix),trim(overrides))

!   Internal subroutines
contains

! ***************************************************************************************

    subroutine argument(i, path)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  SUBROUTINE:       argument
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Reads a command line path and checks for retrieval errors or
    ! **                    truncation.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    get_command_argument
    ! ***********************************************************************************

    !   Input variables
        integer, intent(in) :: i                                !   Argument position

    !   Output variables
        character(*), intent(out) :: path                       !   Complete file name or prefix

    !   Internal variables
        integer :: status                                       !   Command argument status

    ! ***********************************************************************************

        call get_command_argument(i,path,status=status)
        if (status/=0) error stop 'Could not read full MP2 argument'

    ! ***********************************************************************************
    end subroutine

end program
