module network_energy

! ***************************************************************************************
!               * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
! **  MODULE:           network_energy
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Calculates fuel, wall and water temperatures and accounts for
! **                    heat stored in the primary system.
! **
! **  USED MODULES:
! **    network_model_types  Case data, channel fractions and transient state.
! **    network_topology     Coolant routing and flow distribution.
! **
! **  MODULE PUBLIC DATA:
! **    energy_work     Thermal capacities, reference state and matrix storage.
! **
! **  MODULE PUBLIC SUBROUTINES:
! **    prepare_energy  Sets the initial thermal state and capacities.
! **    energy_step     Solves the coupled temperature equations.
! **    accept_energy   Updates the cumulative heat balance.
! **
! **  REFERENCES:
! **    1.              docs/mp1-method.md, thermal model and film correlations.
! **    2.              Patankar, S. V. (1980). Numerical Heat Transfer and Fluid Flow.
! **                    See docs/fortran-references.md [FV].
! **    3.              LAPACK Users' Guide, DGESV.
! ***************************************************************************************

!   Used modules
    use network_model_types, only: dp, core, pump, case_type, channel_split, state_type
    use network_topology, only: coolant_network, through_flow, open_mouth, lane_mixing

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public procedures and data
    public :: energy_work, prepare_energy, energy_step, accept_energy

!   Thermal storage and linear system data
    type :: energy_work
        private
        real(dp), allocatable :: capacity(:), initial(:), heat_shape(:)  !   Capacity [J/K], initial rise [K], power shares [-]
        real(dp), allocatable :: matrix(:, :)                   !   Backward-Euler heat balance [W/K]
        integer, allocatable :: pivots(:)                       !   Row interchanges from DGESV
        real(dp) :: hx_ua                                       !   Counterflow exchanger conductance [W/K]
    end type energy_work

!   LAPACK interface for the dense energy balance
    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import dp
            integer, intent(in) :: n, nrhs, lda, ldb            !   System size, RHS count and leading dimensions
            integer, intent(out) :: ipiv(*), info               !   Row interchanges and solver status
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)     !   Coefficients and RHS overwritten by LU and solution
        end subroutine dgesv
    end interface

!   Module subroutines and functions
contains

! ***************************************************************************************

    pure subroutine channel_film(c, split, flow, k, re, ua)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       channel_film
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Calculates the Reynolds number and wall-to-water conductance
    ! **                    for one axial section of a core channel.
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Flow area, hydraulic diameter and water properties
        type(channel_split), intent(in) :: split                !   Area and mass flow fractions [-]
        real(dp), intent(in) :: flow                            !   Total core flow [kg/s]
        integer, intent(in) :: k                                !   Channel: 1 hot, 2 remainder

    !   Output variables
        real(dp), intent(out) :: re, ua                         !   Reynolds number [-], cell conductance [W/K]

    !   Internal variables
        real(dp) :: rt, pr, f, nt, blend, nu_d                  !   Turbulent Re, Pr, friction, turbulent Nu, weight and Nu [-]

    ! ***********************************************************************************

    !   Channel Reynolds number based on the local mass flux
        re = abs(flow)*split%flow(k)*c%dh/(c%rho*c%nu*c%core_area*split%area(k))

    !   Transition from Nu = 4.36 at Re = 2300 to Gnielinski at Re = 4000
        rt = max(4000._dp, re)
        pr = c%rho*c%cp*c%nu/c%conductivity
        f = (.79_dp*log(rt) - 1.64_dp)**(-2)
        nt = (f/8)*(rt - 1000)*pr/(1 + 12.7_dp*sqrt(f/8)*(pr**(2._dp/3) - 1))
        blend = max(0._dp, min(1._dp, (re - 2300)/1700))
        nu_d = (1 - blend)*4.36_dp + blend*nt

    !   Cell conductance from the film coefficient and wetted area of one axial section
        ua = c%film_factor*nu_d*c%conductivity/c%dh*(4*c%core_area*c%core_length/c%dh)*split%area(k)/c%n

    ! ***********************************************************************************
    end subroutine channel_film

! ***************************************************************************************

    pure real(dp) function counterflow_gain(ua, primary, secondary) result(gain)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  FUNCTION:         counterflow_gain
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Returns the exchanger effectiveness times the smaller heat
    ! **                    capacity rate [W/K].
    ! ***********************************************************************************

    !   Input variables
        real(dp), intent(in) :: ua, primary, secondary          !   Conductance and stream capacity rates [W/K]

    !   Internal variables
        real(dp) :: cmin, ratio, ntu, e                         !   Smaller capacity rate [W/K], ratio, NTU and exponential [-]

    ! ***********************************************************************************

        cmin = min(primary,secondary)
        gain = 0
        if (cmin <= 0) return
        ratio = cmin/max(primary,secondary)
        ntu = ua/cmin

    !   Equal capacity rates: the general expression reduces to 0/0.
        if (1-ratio < 1.e-8_dp) then
            gain = cmin*ntu/(1+ntu)
        else
            e = exp(-ntu*(1-ratio))
            gain = cmin*(1-e)/(1-ratio*e)
        end if

    ! ***********************************************************************************
    end function counterflow_gain

! ***************************************************************************************

    subroutine prepare_energy(c, split, s, w)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       prepare_energy
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Calculates the steady temperatures at the specified initial
    ! **                    power and sets the reference for stored energy.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    channel_film
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Thermal properties and initial conditions
        type(channel_split), intent(in) :: split                !   Channel fractions [-]

    !   Input/output variables
        type(state_type), intent(inout) :: s                    !   Initial temperatures and heat removal

    !   Output variables
        type(energy_work), intent(out) :: w                     !   Capacities, reference state and solver storage

    !   Internal variables
        real(dp), parameter :: pi = acos(-1._dp)
        real(dp) :: re(2), ua, rise, hot_end, cold_end, lmtd    !   Re [-], film conductance [W/K] and temperature differences [K]
        integer :: n, pool, nodes, k, j, cell, outlet

    ! ***********************************************************************************

        n = c%n

    !   Common indexing for temperatures, capacities and matrix rows
    !   Water, wall and fuel occupy 6*n nodes; the plume occupies the next n.
    !   For n = 8: pool 57, cooled return 58 and probe lane 59:66.
        pool = 7*n + 1

    !   Optional cooled return and second chimney lane
        nodes = pool + merge(1,0,c%cooled_return) + merge(n,0,c%exchange_loss>0)
        allocate (s%temperature(nodes), w%capacity(nodes), w%heat_shape(n), w%matrix(nodes, nodes), w%pivots(nodes))

    !   Axial power fractions from the integral between successive cell faces
        do j = 1, n
            w%heat_shape(j) = 1._dp/n - c%axial_shape*(sin(2*pi*j/n) - sin(2*pi*(j-1)/n))/(2*pi)
        end do

    !   Temperature rises relative to the initial inlet temperature
        s%temperature = 0
        do k = 1, 2
            call channel_film(c, split, s%flow(core), k, re(k), ua)
            do j = 1, n

            !   Channel k, axial level j: coolant, wall and fuel indices differ by 2*n.
                cell = (k-1)*n + j
                w%capacity(cell) = c%rho*c%cp*c%core_area*c%core_length*split%area(k)/n
                w%capacity(2*n+cell) = c%wall_capacity*split%area(k)/n
                w%capacity(4*n+cell) = c%fuel_capacity*split%area(k)/n

            !   Coolant heating is cumulative. Wall and fuel rises use the local heat rate.
                s%temperature(cell) = sum(w%heat_shape(:j))*s%power*split%power(k)/(s%flow(core)*split%flow(k)*c%cp)
                s%temperature(2*n+cell) = s%temperature(cell) + s%power*split%power(k)*w%heat_shape(j)/ua
                s%temperature(4*n+cell) = s%temperature(2*n+cell) &
                    + s%power*split%power(k)*w%heat_shape(j)/(c%fuel_wall_ua*split%area(k)/n)
            end do
        end do

    !   Chimney and pool reference conditions
        w%capacity(6*n+1:7*n) = c%rho*c%cp*c%riser_area*(c%height - c%core_length)/n
        w%capacity(pool) = c%rho*c%cp*c%pool_volume
        rise = c%power0/(s%flow(core)*c%cp)
        s%temperature(6*n+1:7*n) = rise
        if (c%cooled_return) then
            s%temperature(pool) = c%pool0 - c%inlet
            w%capacity(pool+1) = c%rho*c%cp*c%return_volume
            if (c%takeoff_cell < n) then

            !   Hot discharge below suction and descending pool water above suction
                outlet = 6*n+c%takeoff_cell
                s%temperature(outlet+1:7*n) = s%temperature(pool)
                s%temperature(outlet) = (1-c%bleed_fraction)*rise + c%bleed_fraction*s%temperature(pool)
            end if
        end if
        if (c%exchange_loss>0) then

        !   The two lanes share the original chimney volume and start at the same temperature.
            w%capacity(6*n+1:7*n) = .5_dp*w%capacity(6*n+1:7*n)
            w%capacity(pool+2:) = w%capacity(6*n+1:7*n)
            s%temperature(pool+2:) = s%temperature(6*n+1:7*n)
        end if
        if (c%secondary_kg_s>0) then

        !   Exchanger conductance from design duty and log-mean temperature difference
            cold_end = c%inlet-c%tower
            hot_end = cold_end+s%temperature(6*n+c%takeoff_cell)-c%power0/(c%secondary_kg_s*c%cp)
            if (min(hot_end,cold_end)<=0) error stop 'Counterflow exchanger has nonpositive design terminal difference'
            lmtd = .5_dp*(cold_end+hot_end)
            if (abs(hot_end-cold_end)>1.e-8_dp*lmtd) lmtd = (hot_end-cold_end)/log(hot_end/cold_end)
            w%hx_ua = c%power0/lmtd
            s%hx_power = c%power0
        end if
        if (allocated(c%mouth_curve)) then
            s%mouth_sink = c%bleed_fraction*c%flow0*c%cp*(c%pool0-c%mouth_curve(0))
            s%sink = s%sink+s%mouth_sink
        end if
        s%min_re = minval(re)
        w%initial = s%temperature

    ! ***********************************************************************************
    end subroutine prepare_energy

! ***************************************************************************************

    subroutine energy_step(c, split, old_temp, s, w, network)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       energy_step
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Assembles and solves the backward Euler energy balances for
    ! **                    one hydraulic iterate.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    channel_film, couple, advect, mouth_flux, dgesv
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Thermal inputs and step size
        type(channel_split), intent(in) :: split                !   Channel fractions [-]
        real(dp), intent(in) :: old_temp(:)                     !   Last accepted temperature rises [K]
        type(coolant_network), intent(in) :: network            !   Current coolant connections and flow rates

    !   Input/output variables
        type(state_type), intent(inout) :: s                    !   Trial temperatures, heat removal and minimum Re
        type(energy_work), intent(inout) :: w                   !   Energy matrix and factorization workspace

    !   Internal variables
        integer :: n, pool, cold, nodes, k, j, cell, info, outlet
        real(dp) :: re(2), ua, hx, secondary, bypass_sink, initial_bypass_sink  !   [-], [W/K], [W/K], [-], [W/K], [W]
        real(dp) :: mouth_inflow, withdraw_temp, bc_rise        !   Mouth inflow [kg/s] and temperature rises [K]

    ! ***********************************************************************************

        n = c%n
        nodes = size(old_temp)
        pool = network%pool
        cold = network%pumped_return
        mouth_inflow = 0
        bc_rise = 0
        if (allocated(c%mouth_curve)) bc_rise = c%mouth_curve(nint(s%time/c%dt))-c%inlet
        hx = 0
        bypass_sink = 0

    !   Energy balance A*T = b: one row per node, one column per temperature
    !   Storage adds C/dt to the diagonal and C*T_old/dt to the right-hand side.
        w%matrix = 0
        do j = 1, nodes
            w%matrix(j, j) = w%capacity(j)/c%dt
        end do

    !   Until DGESV returns, s%temperature holds the right-hand side [W].
        s%temperature = w%capacity/c%dt*old_temp
        if (c%cooled_return) then
            if (s%flow(pump) < 0 .or. s%flow(core) <= 0) error stop 'Reversed cooled return outside exchanger model'
        else
            s%temperature(pool) = s%temperature(pool) - s%sink
        end if
        do k = 1, 2
            call channel_film(c, split, s%flow(core), k, re(k), ua)
            do j = 1, n
                cell = (k-1)*n + j

            !   Conduction and convection within each cell; only the fuel receives power.
                call couple(cell, 2*n+cell, ua)
                call couple(2*n+cell, 4*n+cell, c%fuel_wall_ua*split%area(k)/n)
                s%temperature(4*n+cell) = s%temperature(4*n+cell) + s%power*w%heat_shape(j)*split%power(k)
            end do
        end do

    !   Coolant transport terms for the current hydraulic iterate
        do j = 1, network%count
            associate (link => network%links(j))
                select case (link%kind)
                case (through_flow)
                    call advect(link%left,link%right,link%kg_s*c%cp)
                case (open_mouth)
                    call mouth_flux(link%left,link%right,link%kg_s)
                case (lane_mixing)

                !   Symmetric entrainment between lanes with zero net mass transfer
                    call couple(link%left,link%right,.1_dp*link%kg_s*c%cp/n)
                case default
                    error stop 'Unknown coolant link kind'
                end select
            end associate
        end do
        if (c%cooled_return) then
            if (c%secondary_kg_s>0) then
                hx = counterflow_gain(w%hx_ua,s%flow(pump)*c%cp,c%secondary_kg_s*c%cp)
            else
                secondary = merge(1._dp, max(c%secondary_floor, 1 - s%time/c%secondary_stop), c%hold)

            !   Separate the bypass duty from primary exchanger heat removal.
                initial_bypass_sink = c%bleed_fraction*c%flow0*c%cp*(c%inlet-c%pool0)
                hx = (c%power0-initial_bypass_sink)/(c%inlet + w%initial(network%suction(1)) - c%tower) &
                    *min(s%flow(pump)/c%flow0, secondary)
                bypass_sink = network%bypass_kg_s*c%cp*secondary
                w%matrix(pool,cold) = w%matrix(pool,cold) + bypass_sink
                w%matrix(pool,pool) = w%matrix(pool,pool) - bypass_sink
            end if

        !   Return heat removal based on the flow-weighted suction temperature
            do k = 1, network%suction_count
                outlet = network%suction(k)
                w%matrix(cold,outlet) = w%matrix(cold,outlet)+hx*network%suction_share(k)
            end do
            s%temperature(cold) = s%temperature(cold) + hx*(c%tower-c%inlet)
        end if

    !   DGESV overwrites the matrix with LU factors and the right-hand side
    !   with temperature rises above the initial inlet [K].
        call dgesv(nodes, 1, w%matrix, nodes, w%pivots, s%temperature, nodes, info)
        if (info /= 0) error stop 'Axial energy solve failed'
        if (c%cooled_return) then
            k = network%suction_count
            withdraw_temp = dot_product(s%temperature(network%suction(:k)),network%suction_share(:k))
            s%mouth_sink = mouth_inflow*c%cp*(s%temperature(pool)-bc_rise)
            s%hx_power = hx*(c%inlet+withdraw_temp-c%tower)
            s%sink = s%hx_power + bypass_sink*(s%temperature(cold)-s%temperature(pool)) + s%mouth_sink
        end if
        s%min_re = minval(re)

    !   Internal procedures
    contains

    ! ***********************************************************************************

        subroutine mouth_flux(node, reservoir, flow)
        ! *******************************************************************************
        !           * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
        ! **  SUBROUTINE:       mouth_flux
        ! **  VERSION:          Fortran 2008
        ! *******************************************************************************
        ! **  DESCRIPTION:      Applies the measured mouth temperature to incoming water
        ! **                    only. The pool still supplies the mass.
        ! **
        ! **  CALLED SUBROUTINES:
        ! **    advect
        ! *******************************************************************************

        !   Input variables
            integer, intent(in) :: node, reservoir              !   Chimney mouth and pool nodes
            real(dp), intent(in) :: flow                        !   Positive from chimney to pool [kg/s]

        ! *******************************************************************************

            call advect(node,reservoir,flow*c%cp)
            if (flow<0 .and. allocated(c%mouth_curve)) then
                w%matrix(node,reservoir) = w%matrix(node,reservoir)-flow*c%cp
                s%temperature(node) = s%temperature(node)-flow*c%cp*bc_rise
                mouth_inflow = mouth_inflow-flow
            end if

        ! *******************************************************************************
        end subroutine mouth_flux

    ! ***********************************************************************************

        subroutine advect(left, right, rate)
        ! *******************************************************************************
        !           * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
        ! **  SUBROUTINE:       advect
        ! **  VERSION:          Fortran 2008
        ! *******************************************************************************
        ! **  DESCRIPTION:      Adds equal and opposite enthalpy fluxes to adjacent
        ! **                    cells. Positive flow uses the left cell as the donor.
        ! *******************************************************************************

        !   Input variables
            integer, intent(in) :: left, right                  !   Adjacent coolant nodes
            real(dp), intent(in) :: rate                        !   Signed mass flow times specific heat [W/K]

        !   Internal variables
            integer :: donor                                    !   Upstream matrix column

        ! *******************************************************************************

        !   Flow reversal changes the upstream column, not the two balance rows.
            donor = merge(left, right, rate >= 0)
            w%matrix(left, donor) = w%matrix(left, donor) + rate
            w%matrix(right, donor) = w%matrix(right, donor) - rate

        ! *******************************************************************************
        end subroutine advect

    ! ***********************************************************************************

        subroutine couple(left, right, conductance)
        ! *******************************************************************************
        !           * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
        ! **  SUBROUTINE:       couple
        ! **  VERSION:          Fortran 2008
        ! *******************************************************************************
        ! **  DESCRIPTION:      Adds the symmetric block [+G,-G; -G,+G] for two nodes.
        ! **                    The internal heat transfer cancels in the total balance.
        ! *******************************************************************************

        !   Input variables
            integer, intent(in) :: left, right                  !   Thermally coupled nodes
            real(dp), intent(in) :: conductance                 !   Heat transfer conductance [W/K]

        ! *******************************************************************************

            w%matrix(left, left) = w%matrix(left, left) + conductance
            w%matrix(left, right) = w%matrix(left, right) - conductance
            w%matrix(right, right) = w%matrix(right, right) + conductance
            w%matrix(right, left) = w%matrix(right, left) - conductance

        ! *******************************************************************************
        end subroutine couple

    ! ***********************************************************************************
    end subroutine energy_step

! ***************************************************************************************

    subroutine accept_energy(c, w, old_temp, s)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       accept_energy
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Compares the increase in stored heat with the net energy
    ! **                    supplied over the accepted time step.
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Time increment [s]
        type(energy_work), intent(in) :: w                      !   Heat capacities and initial temperature rises
        real(dp), intent(in) :: old_temp(:)                     !   Last accepted temperature rises [K]

    !   Input/output variables
        type(state_type), intent(inout) :: s                    !   Rate mismatch [W] and cumulative energies [J]

    ! ***********************************************************************************

        s%energy_error = dot_product(w%capacity, s%temperature - old_temp)/c%dt - (s%power - s%sink)
        s%net_input = s%net_input + c%dt*(s%power - s%sink)
        s%stored = dot_product(w%capacity, s%temperature - w%initial)

    ! ***********************************************************************************
    end subroutine accept_energy

end module network_energy
