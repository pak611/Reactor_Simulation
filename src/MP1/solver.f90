module network_solver

! ***************************************************************************************
!               * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
! **  MODULE:           network_solver
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Advances the pump trip calculation by coupling the branch
! **                    momentum balances to the transient energy equations.
! **
! **  USED MODULES:
! **    ieee_arithmetic      Finite value checks.
! **    network_model_types  Case data, channel fractions and transient state.
! **    network_topology     Coolant routing and flow distribution.
! **    network_case_io      Case input and time history output.
! **    network_momentum     Branch momentum and chimney circulation.
! **    network_energy       Energy equations and heat balance residuals.
! **
! **  MODULE PUBLIC SUBROUTINES:
! **    run_network     Initializes and advances the primary circuit.
! **
! **  REFERENCES:
! **    1.              docs/mp1-method.md, numerical checks and operating limits.
! **    2.              cases/mp1/pump_trip.nml
! ***************************************************************************************

!   Used modules
    use ieee_arithmetic, only: ieee_is_finite
    use network_model_types, only: dp, core, pump, flap, case_type, channel_split, state_type, split_channels
    use network_topology, only: coolant_network, route_coolant, core_feed
    use network_case_io, only: read_case, open_history, write_state
    use network_momentum, only: momentum_system, prepare_momentum, advance_momentum, buoyancy_head, momentum_residual
    use network_momentum, only: chimney_exchange
    use network_energy, only: energy_work, prepare_energy, energy_step, accept_energy

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public procedures
    public :: run_network

!   Module subroutines and functions
contains

! ***************************************************************************************

    subroutine run_network(case_path, history_path, override_path)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       run_network
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Initializes a steady hold or pump trip, iterates flow and
    ! **                    temperature at each time level and writes accepted states.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    read_case, prepare_energy, prepare_momentum, chimney_exchange, open_history,
    ! **    write_state, advance_momentum, route_coolant, energy_step, accept_energy
    ! ***********************************************************************************

    !   Input variables
        character(*), intent(in) :: case_path, history_path     !   Base namelist and output CSV
        character(*), optional, intent(in) :: override_path     !   Optional scenario namelist

    !   Internal variables
        type(case_type) :: c                                    !   Case after overrides
        type(channel_split) :: split                            !   Core area, flow and power fractions [-]
        type(state_type) :: state                               !   Current iterate until convergence
        type(momentum_system) :: flow                           !   Fixed branch coefficients
        type(coolant_network) :: network                        !   Active coolant links
        type(energy_work) :: energy                             !   Energy coefficients and reference state
        real(dp), allocatable :: old_temp(:)                    !   Last accepted temperature rises [K]
        real(dp) :: old_flow(3), corrected_head                 !   Previous flows [kg/s], revised buoyancy [Pa]
        real(dp) :: old_exchange, rate, exchange_error          !   Previous and trial rates [kg/s], residual [Pa]
        integer :: step, inner, history                         !   Time step, coupling iteration and CSV unit

    ! ***********************************************************************************

    !   Base case and optional scenario overrides
        call read_case(case_path, c, override_path)
        split = split_channels(c)

    !   Initial core flow with the flap seated and pump bypass removed
        state%flow = [core_feed(c,c%flow0,0._dp), c%flow0, 0._dp]
        state%power = c%power0
        state%sink = c%power0
        state%pump_head = c%head0

    !   Initial temperatures set the buoyancy used to calibrate the hydraulic losses.
        call prepare_energy(c, split, state, energy)
        state%buoyancy = buoyancy_head(c, split, state%temperature)
        call prepare_momentum(c, state, flow)
        exchange_error = 0
        if (c%exchange_loss>0) then
            call chimney_exchange(c,state,0._dp,rate,exchange_error)
            if (exchange_error>1.e-7_dp) error stop 'Two-stream initialization requires forced pretrip circulation'
        end if
        call open_history(history_path, history, c)
        call write_state(history, c, split, state)

    !   Physical time steps following the initial record at t = 0
        do step = 1, c%steps
            state%time = step*c%dt
            if (.not. c%hold) then

            !   Pump pressure rundown: inertial tail or finite stop
                if (c%inertial_rundown) then
                    state%pump_head = c%head0/(1 + state%time/c%rundown)**2
                else
                    state%pump_head = c%head0*max(0._dp, 1 - state%time/c%rundown)**2
                end if
                state%power = trip_power(c, state%time)
                state%sink = 0
            end if

        !   Keep the last accepted state fixed during all backward Euler iterations.
            old_temp = state%temperature
            old_flow = state%flow
            old_exchange = state%exchange

        !   Coupled flow and temperature iterations at the same physical time
            do inner = 1, 30
                call advance_momentum(c, flow, old_flow, state)
                if (c%exchange_loss>0) then
                    call chimney_exchange(c,state,old_exchange,rate,exchange_error)
                    state%exchange = rate
                end if

            !   Coolant links for the current branch and exchange rates
                call route_coolant(c, split, state%flow, state%exchange, network)

            !   Implicit energy balance using network%links(1:network%count)
                call energy_step(c, split, old_temp, state, energy, network)

            !   Evaluate the exchange residual at the rate used in the energy balance.
                corrected_head = buoyancy_head(c, split, state%temperature)
                if (c%exchange_loss>0) call chimney_exchange(c,state,old_exchange,rate,exchange_error)

            !   Opposing segment errors can cancel in the total buoyancy head.
                if (max(abs(corrected_head - state%buoyancy),exchange_error) < 1.e-7_dp) then
                    if (.not. c%five_branch) exit
                    state%buoyancy = corrected_head
                    if (momentum_residual(c,flow,old_flow,state) < 1.e-7_dp) exit
                end if
                state%buoyancy = corrected_head
            end do
            if (inner > 30) error stop 'Coupled thermal/hydraulic iteration did not converge'
            state%buoyancy = corrected_head

        !   Accumulate energy once per accepted step and check conservation before output.
            state%momentum_error = max(momentum_residual(c, flow, old_flow, state),exchange_error)
            call accept_energy(c, energy, old_temp, state)
            if (.not. all(ieee_is_finite([state%temperature, state%flow, state%energy_error, state%momentum_error])) .or. &
                abs(state%flow(core) - core_feed(c,state%flow(pump),state%flow(flap))) > 1.e-8_dp .or. &
                state%momentum_error > 1.e-5_dp .or. abs(state%energy_error) > 1.e-6_dp*c%power0) &
                error stop 'Nonfinite or unbalanced step'
            call write_state(history, c, split, state)
        end do
        close (history)

    ! ***********************************************************************************
    end subroutine run_network

! ***************************************************************************************

    pure real(dp) function trip_power(c, time) result(power)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  FUNCTION:         trip_power
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Blends the initial power into the prescribed decay curve over
    ! **                    the rod insertion interval [W].
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Initial power and rod schedule
        real(dp), intent(in) :: time                            !   Time since trip [s]

    !   Internal variables
        real(dp) :: fraction                                    !   Fraction of insertion interval elapsed [-]

    ! ***********************************************************************************

    !   Linear insertion fraction and shifted power-law decay
        fraction = min(1._dp, max(0._dp, (time - c%rod_start)/(c%rod_end - c%rod_start)))
        power = c%power0*((1 - fraction) + fraction*c%decay_fraction*(1 + max(time - c%rod_start, 0._dp))**(-.2_dp))

    ! ***********************************************************************************
    end function trip_power

end module network_solver
