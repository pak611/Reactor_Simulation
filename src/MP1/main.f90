program pump_trip

!   Used modules
    use network_solver, only: run_network

!   All variables must be declared
    implicit none

!   Variables
    character(1024) :: case_path, history_path, override_path   !   Base case, history and optional override files

! ***************************************************************************************

!   Command line: base case, output history and optional overrides
    if (command_argument_count() < 2 .or. command_argument_count() > 3) &
        error stop 'Usage: pump_trip case.nml history.csv [overrides.nml]'
    call get_command_argument(1, case_path)
    call get_command_argument(2, history_path)

!   Scenario inputs replace only the specified namelist fields.
    if (command_argument_count() == 3) then
        call get_command_argument(3, override_path)
        call run_network(trim(case_path), trim(history_path), trim(override_path))
    else
        call run_network(trim(case_path), trim(history_path))
    end if

end program pump_trip
