module network_momentum

! ***************************************************************************************
!               * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
! **  MODULE:           network_momentum
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Calculates branch flow rates and reduced pressures for the three-
! **                    and five-branch networks.
! **
! **  USED MODULES:
! **    network_model_types  Case data, channel fractions and transient state.
! **    network_topology     Coolant routing and flow distribution.
! **
! **  MODULE PUBLIC DATA:
! **    momentum_system  Branch inertances and quadratic loss coefficients.
! **
! **  MODULE PUBLIC SUBROUTINES:
! **    prepare_momentum  Calibrates the initial pressure losses.
! **    advance_momentum  Solves for pressure and branch flows.
! **    chimney_exchange  Calculates internal chimney circulation.
! **
! **  MODULE PUBLIC FUNCTIONS:
! **    buoyancy_head      Integrates the core and riser buoyancy.
! **    momentum_residual  Checks the active pressure balances.
! **
! **  REFERENCES:
! **    1.              docs/mp1-method.md, hydraulic balances and flap constraints.
! ***************************************************************************************

!   Used modules
    use network_model_types, only: dp, core, pump, flap, case_type, channel_split, state_type, replay_open
    use network_topology, only: core_feed

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public procedures and data
    public :: momentum_system, prepare_momentum, buoyancy_head, advance_momentum, momentum_residual, chimney_exchange

!   Hydraulic coefficients in branch order
    type :: momentum_system
        private
        real(dp) :: inertia(3), loss(3)                         !   Branch inertance [1/m] and loss [Pa/(kg/s)^2]
        real(dp) :: riser_i(2), riser_k(2)                      !   Lower and upper riser coefficients, upward positive
    end type momentum_system

!   Module subroutines and functions
contains

! ***************************************************************************************

    pure real(dp) function buoyancy_head(c, split, temp) result(head)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  FUNCTION:         buoyancy_head
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Calculates the buoyancy pressure of the core and chimney
    ! **                    relative to a column at pool temperature [Pa].
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Geometry and water properties
        type(channel_split), intent(in) :: split                !   Channel area fractions [-]
        real(dp), intent(in) :: temp(:)                         !   Cell temperature rises [K]

    !   Internal variables
        real(dp), parameter :: g = 9.81_dp                      !   Gravitational acceleration [m/s^2]
        integer :: n

    ! ***********************************************************************************

        n = c%n

    !   Channel area weighting and pool reference column at node 7*n+1
        head = c%rho*g*c%beta*(c%core_length*(split%area(1)*sum(temp(:n)) + split%area(2)*sum(temp(n+1:2*n)))/n &
            + (c%height - c%core_length)*sum(temp(6*n+1:7*n))/n - c%height*temp(7*n+1))

    !   Replace the plume temperature by the mean of the two lanes.
        if (c%exchange_loss>0) head = head + c%rho*g*c%beta*(c%height-c%core_length)*.5_dp &
            *sum(temp(7*n+3:8*n+2)-temp(6*n+1:7*n))/n

    ! ***********************************************************************************
    end function buoyancy_head

! ***************************************************************************************

    pure subroutine chimney_exchange(c, s, previous, rate, residual)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       chimney_exchange
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Balances plume buoyancy against throughflow dynamic pressure,
    ! **                    exchange inertia and losses in the two lanes.
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Chimney geometry and loss data
        type(state_type), intent(in) :: s                       !   Trial temperatures, flow and circulation
        real(dp), intent(in) :: previous                        !   Last accepted exchange rate [kg/s]

    !   Output variables
        real(dp), intent(out) :: rate, residual                 !   New exchange rate [kg/s], trial residual [Pa]

    !   Internal variables
        real(dp) :: length, mouth, drive, a, k, force           !   [m], [K], [Pa], [1/(m s)], [Pa/(kg/s)^2], [Pa]
        integer :: n

    ! ***********************************************************************************

        n = c%n
        length = c%height-c%core_length
        mouth = s%temperature(7*n+1)
        if (allocated(c%mouth_curve)) mouth = c%mouth_curve(nint(s%time/c%dt))-c%inlet

    !   Plume buoyancy relative to mouth water, less the dynamic pressure of the net riser flow
        drive = c%rho*9.81_dp*c%beta*length*(sum(s%temperature(6*n+1:7*n))/n-mouth) &
            - .5_dp/c%rho*(s%flow(core)/c%riser_area)**2
        a = 4*length/(c%riser_area*c%dt)
        k = c%exchange_loss/(c%rho*(.5_dp*c%riser_area)**2)

    !   Inertia can sustain exchange after the driving pressure changes sign.
    !   The combined forcing sets the nonnegative circulation rate.
        force = drive+a*previous
        rate = 2*max(force,0._dp)/(a+sqrt(a*a+4*k*max(force,0._dp)))

    !   Residual of the supplied iterate, not of the new quadratic root
        residual = abs(s%exchange*(a+k*s%exchange)-max(force,0._dp))

    ! ***********************************************************************************
    end subroutine chimney_exchange

! ***************************************************************************************

    subroutine prepare_momentum(c, s, w)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       prepare_momentum
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Determines branch inertances and losses at the heated
    ! **                    operating point and checks that the flap can remain seated.
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Operating point and loss distribution

    !   Input/output variables
        type(state_type), intent(inout) :: s                    !   Initial pressures and momentum residual [Pa]

    !   Output variables
        type(momentum_system), intent(out) :: w                 !   Calibrated hydraulic coefficients

    !   Internal variables
        real(dp) :: length(2), head(2), loop_head               !   Riser lengths [m] and buoyancy and loop heads [Pa]

    ! ***********************************************************************************

    !   Series inertances for the core and riser, pumped return and flap
        w%inertia = [c%core_length/c%core_area + (c%height - c%core_length)/c%riser_area, &
                     c%pump_length/c%pump_area, c%flap_length/c%flap_area]

    !   Use core flow after bypass when calibrating the shared pressure loss.
        w%loss = [c%shared_loss_fraction, 1 - c%shared_loss_fraction, 0._dp]*(c%head0 + s%buoyancy)/c%flow0**2
        w%loss(flap) = c%flap_loss
        w%loss(core) = w%loss(core)/(1-c%bleed_fraction)**2
        s%return_dp = s%buoyancy - w%loss(core)*s%flow(core)**2
        if (c%five_branch) then

        !   Chimney lengths measured to the actual suction face on the thermal grid
            length = (c%height-c%core_length)*[c%takeoff_cell,c%n-c%takeoff_cell]/c%n
            w%riser_i = length/c%riser_area
            w%riser_k = c%chimney_loss*length/sum(length)/(2*c%rho*c%riser_area**2)
            head = riser_heads(c,s%temperature)

        !   Only the lower chimney contributes to the initial pumped loop loss.
            loop_head = c%head0+s%buoyancy-head(2)
            w%inertia(core) = c%core_length/c%core_area
            w%loss(core) = c%shared_loss_fraction*loop_head/s%flow(core)**2-w%riser_k(1)
            if (w%loss(core)<=0) error stop 'Chimney resistance exceeds the calibrated shared loss'
            w%loss(pump) = (1-c%shared_loss_fraction)*loop_head/c%flow0**2
            s%outlet_dp = s%buoyancy-sum(head)-w%loss(core)*s%flow(core)**2
            s%suction_dp = s%outlet_dp+head(1)-w%riser_k(1)*s%flow(core)**2
            s%return_dp = s%suction_dp+head(2)+w%riser_k(2)*(s%flow(core)-s%flow(pump))**2
        end if
        if (.not. c%stuck .and. s%return_dp > c%cracking_pa) error stop 'Specified initial state cannot hold the flap closed'
        if (c%five_branch) then
            s%momentum_error = momentum_residual(c,w,s%flow,s)
        else
            s%momentum_error = abs(s%return_dp + s%pump_head - w%loss(pump)*c%flow0**2)
        end if

    ! ***********************************************************************************
    end subroutine prepare_momentum

! ***************************************************************************************

    subroutine advance_momentum(c, w, old_flow, s)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       advance_momentum
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Bisects the reduced pressure difference until the implicit
    ! **                    branch flows satisfy core inlet continuity.
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Step size, valve law and replay options
        type(momentum_system), intent(in) :: w                  !   Branch inertance and loss coefficients
        real(dp), intent(in) :: old_flow(3)                     !   Last accepted branch flows [kg/s]

    !   Input/output variables
        type(state_type), intent(inout) :: s                    !   Branch flows [kg/s] and reduced pressures [Pa]

    !   Internal variables
        real(dp) :: lo, hi, bound, a(3), force(3), closed_core, trial, head(2), loss(3), rise, upper
        integer :: iter, step                                   !   Bisection iteration and boundary record index

    ! ***********************************************************************************

    !   Three-branch pressure bracket: pool relative to inlet [Pa]
        bound = c%head0 + abs(s%buoyancy) + c%cracking_pa + maxval(abs(w%inertia*old_flow))/c%dt + 1
        a = w%inertia/c%dt
        loss = w%loss
        rise = s%buoyancy
        if (c%five_branch) then

        !   The core and lower chimney carry the same flow. Adding their balances
        !   eliminates outlet pressure; the trial pressure is then suction minus inlet.
            head = riser_heads(c,s%temperature)
            rise = rise-head(2)
            a(core) = a(core)+w%riser_i(1)/c%dt
            loss(core) = loss(core)+w%riser_k(1)
            bound = c%head0+abs(rise)+maxval(abs(a*old_flow))+1
        end if
        step = nint(s%time/c%dt)
        if (allocated(c%primary_curve)) then
            closed_core = core_feed(c,c%primary_curve(step),0._dp)
            bound = max(bound, abs(s%buoyancy-a(core)*(closed_core-old_flow(core))-w%loss(core)*closed_core**2)+1)
        end if
        lo = -bound
        hi = bound
        do iter = 1, 64
            trial = (hi + lo)/2

        !   The old-flow term in each branch adds (inertance/dt)*old_flow to the drive [Pa].
            force(core:pump) = [rise-trial, s%pump_head+trial]+a(core:pump)*old_flow(core:pump)

        !   Signed backward Euler flow rates
            s%flow(core:pump) = branch_rate(force(core:pump),a(core:pump),loss(core:pump))
            if (allocated(c%primary_curve)) s%flow(pump) = c%primary_curve(step)
            s%return_dp = trial
            if (c%five_branch) then
                s%suction_dp = trial
                s%outlet_dp = trial-head(1)+riser_drop(c,w,1,s%flow(core),old_flow(core))

            !   Suction continuity sets upper flow. Upper momentum sets pool pressure.
                upper = s%flow(core)-s%flow(pump)
                s%return_dp = trial+head(2)-riser_drop(c,w,2,upper,old_flow(core)-old_flow(pump))
            end if
            force(flap) = s%return_dp-merge(0._dp,c%cracking_pa,replay_open(c,s%time))+a(flap)*old_flow(flap)
            s%flow(flap) = branch_rate(force(flap),a(flap),loss(flap))

        !   Mechanical release permits reverse flow; the passive valve does not.
            if (c%imposed_open_s >= 0) then
                if (.not. replay_open(c,s%time)) s%flow(flap) = 0
            else
                s%flow(flap) = merge(0._dp, max(0._dp, s%flow(flap)), c%stuck)
            end if

        !   Excess return flow reduces the upper pressure bound.
            if (core_feed(c,s%flow(pump),s%flow(flap)) > s%flow(core)) then
                hi = trial
            else
                lo = trial
            end if
        end do

    !   In primary replay the prescribed flow determines the required pump head.
        if (allocated(c%primary_curve)) s%pump_head = a(pump)*(s%flow(pump)-old_flow(pump)) &
            - s%return_dp+w%loss(pump)*s%flow(pump)**2

    ! ***********************************************************************************
    end subroutine advance_momentum

! ***************************************************************************************

    pure real(dp) function momentum_residual(c, w, old_flow, s) result(residual)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  FUNCTION:         momentum_residual
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Returns the largest branch pressure imbalance [Pa], allowing
    ! **                    a seated flap to support a closing load.
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Step size and valve constraints
        type(momentum_system), intent(in) :: w                  !   Branch coefficients
        real(dp), intent(in) :: old_flow(3)                     !   Last accepted flows [kg/s]
        type(state_type), intent(in) :: s                       !   Trial pressures and flows

    !   Internal variables
        real(dp) :: slack, head(2), upper, drop(3)              !   Valve load [Pa], heads [Pa], flow [kg/s] and drops [Pa]

    ! ***********************************************************************************

    !   Pressure residuals for the active branch arrangement
        if (c%five_branch) then
            head = riser_heads(c,s%temperature)
            upper = s%flow(core)-s%flow(pump)
            drop = w%inertia*(s%flow-old_flow)/c%dt+w%loss*s%flow*abs(s%flow)
            residual = max(abs(drop(core)+s%outlet_dp-(s%buoyancy-sum(head))), &
                abs(riser_drop(c,w,1,s%flow(core),old_flow(core))+s%suction_dp-s%outlet_dp-head(1)), &
                abs(riser_drop(c,w,2,upper,old_flow(core)-old_flow(pump))+s%return_dp-s%suction_dp-head(2)), &
                abs(drop(pump)-s%suction_dp-s%pump_head))
        else
            residual = max(abs(w%inertia(core)*(s%flow(core) - old_flow(core))/c%dt + s%return_dp - s%buoyancy &
                               + w%loss(core)*s%flow(core)*abs(s%flow(core))), &
                           abs(w%inertia(pump)*(s%flow(pump) - old_flow(pump))/c%dt - s%return_dp - s%pump_head &
                               + w%loss(pump)*s%flow(pump)*abs(s%flow(pump))))
        end if

    !   Open valve and seated valve constraints
        if (replay_open(c,s%time)) then
            residual = max(residual, abs(w%inertia(flap)*(s%flow(flap)-old_flow(flap))/c%dt - s%return_dp &
                + w%loss(flap)*s%flow(flap)*abs(s%flow(flap))))
        else if (.not. c%stuck .and. c%imposed_open_s < 0) then

        !   Only an opening imbalance contributes to the residual of a seated flap.
            slack = w%inertia(flap)*(s%flow(flap) - old_flow(flap))/c%dt - s%return_dp + c%cracking_pa &
                + w%loss(flap)*s%flow(flap)**2
            residual = max(residual, merge(abs(slack), max(0._dp, -slack), s%flow(flap) > 0))
        end if

    ! ***********************************************************************************
    end function momentum_residual

! ***************************************************************************************

    elemental real(dp) function branch_rate(force,a,k)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  FUNCTION:         branch_rate
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Solves a*m + k*m*abs(m) = force for the signed mass flow
    ! **                    [kg/s] without subtracting nearly equal roots.
    ! ***********************************************************************************

    !   Input variables
        real(dp), intent(in) :: force,a,k                       !   Drive [Pa], inertia/dt [1/(m s)], loss [Pa/(kg/s)^2]

    ! ***********************************************************************************

        branch_rate = 2*force/(a+sqrt(a*a+4*k*abs(force)))

    ! ***********************************************************************************
    end function branch_rate

! ***************************************************************************************

    pure function riser_heads(c,temp) result(head)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  FUNCTION:         riser_heads
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Integrates buoyancy separately below and above the side
    ! **                    takeoff, using the pool as the reference column.
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Riser geometry and water properties
        real(dp), intent(in) :: temp(:)                         !   Cell temperature rises [K]

    !   Output and internal variables
        real(dp) :: head(2), excess(c%n)                        !   Lower and upper heads [Pa], local excess [K]
        integer :: n,j                                          !   Riser cell count and takeoff face

    ! ***********************************************************************************

    !   Temperature excess in each chimney segment
        n = c%n
        j = c%takeoff_cell
        excess = temp(6*n+1:7*n)-temp(7*n+1)
        if (c%exchange_loss>0) excess = .5_dp*(excess+temp(7*n+3:8*n+2)-temp(7*n+1))
        head = c%rho*9.81_dp*c%beta*(c%height-c%core_length)/n*[sum(excess(:j)),sum(excess(j+1:))]

    ! ***********************************************************************************
    end function riser_heads

! ***************************************************************************************

    pure real(dp) function riser_drop(c,w,j,rate,previous)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  FUNCTION:         riser_drop
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Returns the sum of inertia and signed quadratic drag for one
    ! **                    chimney segment [Pa].
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Time increment
        type(momentum_system), intent(in) :: w                  !   Riser inertances and losses
        integer, intent(in) :: j                                !   Segment: 1 lower, 2 upper
        real(dp), intent(in) :: rate,previous                   !   Current and previous mass flow [kg/s]

    ! ***********************************************************************************

        riser_drop = w%riser_i(j)*(rate-previous)/c%dt+w%riser_k(j)*rate*abs(rate)

    ! ***********************************************************************************
    end function riser_drop

end module network_momentum
