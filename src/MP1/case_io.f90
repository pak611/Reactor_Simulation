module network_case_io

! ***************************************************************************************
!               * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
! **  MODULE:           network_case_io
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Reads pump trip cases and boundary records. Writes the balance
! **                    history and calculated instrument readings.
! **
! **  USED MODULES:
! **    ieee_arithmetic      Finite value checks.
! **    iso_fortran_env      End-of-file status.
! **    network_model_types  Case data, channel fractions and transient state.
! **    network_topology     Chimney lane flow rates.
! **
! **  MODULE PUBLIC SUBROUTINES:
! **    read_case       Reads and checks the base case and overrides.
! **    open_history    Creates the case-specific CSV header.
! **    write_state     Writes an accepted time level.
! **
! **  REFERENCES:
! **    1.              cases/mp1/pump_trip.nml
! **    2.              python/runs/mp1.py, case overrides and history columns.
! ***************************************************************************************

!   Used modules
    use ieee_arithmetic, only: ieee_is_finite
    use iso_fortran_env, only: iostat_end
    use network_model_types, only: dp, core, pump, flap, case_type, channel_split, state_type
    use network_topology, only: lane_flows

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public procedures
    public :: read_case, open_history, write_state

!   Module subroutines and functions
contains

! ***************************************************************************************

    subroutine read_case(path, c, override_path)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       read_case
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Reads the screen namelist and optional overrides. Checks the
    ! **                    geometry, operating conditions and event times.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    read_curve
    ! ***********************************************************************************

    !   Input variables
        character(*), intent(in) :: path                        !   Base namelist file
        character(*), optional, intent(in) :: override_path     !   Optional scenario file

    !   Output variables
        type(case_type), intent(out) :: c                       !   Validated inputs and boundary records

    !   Internal variables
        integer :: unit, n                                      !   Namelist unit and cells per axial column
        real(dp) :: power0, flow0, head0, inlet, height, rundown, rod_start, rod_end, duration, dt
        real(dp) :: core_length, core_area, dh, riser_area, pool_volume, pump_length, pump_area, flap_length, flap_area
        real(dp) :: shared_loss_fraction, flap_loss, cracking_pa, rho, cp, nu, conductivity, beta
        real(dp) :: fuel_capacity, wall_capacity, fuel_wall_ua, film_factor  !   [J/K], [J/K], [W/K], [-]
        real(dp) :: hot_fraction, hot_power_factor, hot_flow_factor, axial_shape, decay_fraction  !   Channel and source factors [-]
        real(dp) :: pool0, tower, return_volume, secondary_stop  !   [deg C], [deg C], [m^3], [s]
    !   Takeoff [m], bypass [m^3/h], release [s], capacity fraction [-] and secondary flow [kg/s]
        real(dp) :: takeoff_z, interconnection_m3_h, imposed_open_s, secondary_floor, secondary_kg_s
        real(dp) :: exchange_loss, chimney_loss                 !   Circulation and bulk loss coefficients [-]
        logical :: five_branch
        character(1024) :: mouth_file, primary_file             !   Mouth temperature and primary flow records
        integer :: takeoff_cell                                 !   Suction face counted from core top
        logical :: stuck, hold, inertial_rundown, cooled_return

    !   Case namelist
        namelist /screen/ power0, flow0, head0, inlet, height, rundown, rod_start, rod_end, duration, core_length, core_area, &
            dh, riser_area, pool_volume, pump_length, pump_area, flap_length, flap_area, shared_loss_fraction, flap_loss, &
            cracking_pa, rho, cp, nu, conductivity, beta, fuel_capacity, wall_capacity, fuel_wall_ua, film_factor, &
            hot_fraction, hot_power_factor, hot_flow_factor, axial_shape, decay_fraction, n, dt, stuck, hold, &
            inertial_rundown, cooled_return, pool0, tower, return_volume, secondary_stop, takeoff_z, interconnection_m3_h, &
            imposed_open_s, secondary_floor, secondary_kg_s, exchange_loss, mouth_file, primary_file, five_branch, chimney_loss

    ! ***********************************************************************************

    !   Default options and sentinels for required inputs
        five_branch = .false.; chimney_loss = 1
        power0 = -1; flow0 = -1; head0 = -1; inlet = -1; height = -1
        rundown = -1; rod_start = -1; rod_end = -1; duration = -1; dt = -1
        core_length = -1; core_area = -1; dh = -1; riser_area = -1; pool_volume = -1
        pump_length = -1; pump_area = -1; flap_length = -1; flap_area = -1
        shared_loss_fraction = -1; flap_loss = -1; cracking_pa = -1
        rho = -1; cp = -1; nu = -1; conductivity = -1; beta = -1
        fuel_capacity = -1; wall_capacity = -1; fuel_wall_ua = -1; film_factor = -1
        hot_fraction = -1; hot_power_factor = -1; hot_flow_factor = -1; axial_shape = -1; decay_fraction = -1
        n = 0; stuck = .false.; hold = .false.
        inertial_rundown = .false.; cooled_return = .false.
        pool0 = -1; tower = -1; return_volume = -1; secondary_stop = -1
        takeoff_z = -1; interconnection_m3_h = 0; imposed_open_s = -1; secondary_floor = 0
        secondary_kg_s = 0
        exchange_loss = 0; mouth_file = ''; primary_file = ''
        open (newunit=unit, file=path, status='old', action='read')
        read (unit, nml=screen)
        close (unit)

    !   Retain base values for fields omitted from the scenario.
        if (present(override_path)) then
            open (newunit=unit, file=override_path, status='old', action='read')
            read (unit, nml=screen)
            close (unit)
        end if

    !   Geometry, flow split and boundary conditions
        if (cooled_return .and. (pool0 < 0 .or. tower < 0 .or. tower >= inlet .or. &
            return_volume <= 0 .or. (secondary_kg_s <= 0 .and. secondary_stop <= 0) .or. height-core_length < 1.5_dp)) &
            error stop 'Invalid cooled return inputs or chimney probe elevations'
        if (n < 2 .or. min(power0, flow0, head0, height, rundown, dt, duration, core_length, core_area, dh, riser_area, &
            pool_volume, pump_length, pump_area, flap_length, flap_area, flap_loss, rho, cp, nu, conductivity, fuel_capacity, &
            wall_capacity, fuel_wall_ua, film_factor, hot_flow_factor, hot_power_factor) <= 0) error stop 'Invalid positive input'
        if (core_length >= height .or. rod_start < 0 .or. rod_end <= rod_start .or. cracking_pa < 0 .or. beta < 0 .or. &
            min(hot_fraction, shared_loss_fraction) <= 0 .or. max(hot_fraction, shared_loss_fraction) >= 1 .or. &
            hot_fraction*max(hot_power_factor, hot_flow_factor) >= 1 .or. abs(axial_shape) >= 1 .or. &
            decay_fraction < 0 .or. decay_fraction >= 1) error stop 'Invalid geometry, schedule, loss or channel split'

    !   Locate suction at the nearest riser face; the cell below supplies the pump.
        takeoff_cell = n
        if (takeoff_z > 0) takeoff_cell = nint(n*takeoff_z/(height-core_length))
        if (interconnection_m3_h < 0 .or. interconnection_m3_h*rho/3600 >= flow0 .or. &
            ((interconnection_m3_h > 0 .or. takeoff_z > 0) .and. &
            (.not. cooled_return .or. takeoff_cell < 1 .or. takeoff_cell >= n .or. interconnection_m3_h <= 0))) &
            error stop 'Side takeoff requires an interior riser face and a positive pool bypass below primary flow'
        if (five_branch .and. (takeoff_cell >= n .or. .not. cooled_return .or. len_trim(primary_file)>0)) &
            error stop 'Five branches require interior side suction and solved primary flow'
        if (.not. ieee_is_finite(chimney_loss) .or. chimney_loss < 0) error stop 'Invalid bulk chimney loss'
        if (interconnection_m3_h > 0 .and. (pool0 > inlet .or. &
            interconnection_m3_h*rho/3600*cp*(inlet-pool0) >= power0)) error stop 'Invalid pretrip heat removal split'
        if (imposed_open_s >= 0 .and. (.not. cooled_return .or. stuck .or. &
            abs(imposed_open_s-dt*nint(imposed_open_s/dt)) > 1.e-9_dp)) error stop 'Invalid mechanical-opening replay'
        if (secondary_floor < 0 .or. secondary_floor > 1 .or. (secondary_floor > 0 .and. .not. cooled_return)) &
            error stop 'Invalid secondary rundown floor'
        if (.not. ieee_is_finite(secondary_kg_s) .or. secondary_kg_s < 0) error stop 'Invalid secondary mass flow'
        if (secondary_kg_s > 0 .and. (.not. cooled_return .or. secondary_stop > 0 .or. secondary_floor > 0 .or. &
            (interconnection_m3_h > 0 .and. abs(pool0-inlet)>1.e-9_dp))) &
            error stop 'Running secondary requires cooled return, no secondary trip, and isothermal initial bypass'
        if (.not. ieee_is_finite(exchange_loss) .or. exchange_loss < 0 .or. (exchange_loss > 0 .and. takeoff_cell == n) &
            .or. (len_trim(mouth_file)>0 .and. (takeoff_cell == n .or. hold))) error stop 'Invalid chimney transport case'

    !   Convert bypass flow from m^3/h to a fraction of the initial pump mass flow.
        c = case_type(power0=power0, flow0=flow0, head0=head0, inlet=inlet, height=height, core_length=core_length, &
            core_area=core_area, dh=dh, riser_area=riser_area, pool_volume=pool_volume, pump_length=pump_length, &
            pump_area=pump_area, flap_length=flap_length, flap_area=flap_area, shared_loss_fraction=shared_loss_fraction, &
            flap_loss=flap_loss, cracking_pa=cracking_pa, rho=rho, cp=cp, nu=nu, conductivity=conductivity, beta=beta, &
            fuel_capacity=fuel_capacity, wall_capacity=wall_capacity, fuel_wall_ua=fuel_wall_ua, film_factor=film_factor, &
            hot_fraction=hot_fraction, hot_power_factor=hot_power_factor, hot_flow_factor=hot_flow_factor, &
            axial_shape=axial_shape, decay_fraction=decay_fraction, rundown=rundown, rod_start=rod_start, &
            rod_end=rod_end, duration=duration, dt=dt, inertial_rundown=inertial_rundown, cooled_return=cooled_return, &
            pool0=pool0, tower=tower, return_volume=return_volume, secondary_stop=secondary_stop, secondary_floor=secondary_floor, &
            takeoff_cell=takeoff_cell, bleed_fraction=interconnection_m3_h*rho/(3600*flow0), imposed_open_s=imposed_open_s, &
            n=n, steps=nint(duration/dt), stuck=stuck, hold=hold, exchange_loss=exchange_loss, secondary_kg_s=secondary_kg_s, &
            five_branch=five_branch, chimney_loss=chimney_loss)

    !   Time grid and prescribed events
        if (c%steps < 1 .or. abs(c%steps*dt - duration) > 1.e-9_dp .or. &
            maxval(abs([rod_start, rod_end] - dt*nint([rod_start, rod_end]/dt))) > 1.e-9_dp .or. &
            (.not. inertial_rundown .and. abs(rundown-dt*nint(rundown/dt)) > 1.e-9_dp)) &
            error stop 'Time step must align with events and output end time'

    !   Optional temperature and primary flow records
        if (len_trim(mouth_file)>0) call read_curve(trim(mouth_file), c%dt, c%steps, c%mouth_curve, positive=.false.)
        if (len_trim(primary_file)>0) then
            if (.not. cooled_return .or. hold) error stop 'Primary replay requires a transient cooled-return case'
            call read_curve(trim(primary_file), c%dt, c%steps, c%primary_curve, positive=.true.)
            c%primary_curve = c%primary_curve*c%rho/3600
            if (abs(c%primary_curve(0)-c%flow0)>1.e-8_dp) error stop 'Primary replay must start at the common operating point'
        end if

    ! ***********************************************************************************
    end subroutine read_case

! ***************************************************************************************

    subroutine read_curve(path, dt, steps, curve, positive)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       read_curve
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Interpolates a trip-relative record onto the time grid. The
    ! **                    first sample must be at zero and the last must cover the run.
    ! ***********************************************************************************

    !   Input and output variables
        character(*), intent(in) :: path                        !   Time and sample pairs
        real(dp), intent(in) :: dt                              !   Time increment [s]
        integer, intent(in) :: steps                            !   Number of time intervals
        real(dp), allocatable, intent(out) :: curve(:)          !   Values at steps 0 through steps [deg C or m^3/h]
        logical, intent(in) :: positive                         !   Require positive primary flow samples

    !   Internal variables
        integer :: unit, ios, step
        real(dp) :: t0, v0, t1, v1, t                           !   Sample times [s], values and grid time [s]
        character(256) :: row

    ! ***********************************************************************************

        open(newunit=unit, file=path, status='old', action='read')
        read(unit,'(a)',iostat=ios) row
        if (ios /= 0) error stop 'Missing first forcing sample'
        read(row,*,iostat=ios) t0,v0
        if (ios /= 0) error stop 'Malformed first forcing sample'
        if (.not. all(ieee_is_finite([t0,v0])) .or. abs(t0)>1.e-9_dp) error stop 'Forcing record must start at trip'
        if (positive .and. v0<=0) error stop 'Nonpositive primary-flow sample'

    !   Boundary samples start at step zero, the trip instant.
        allocate(curve(0:steps))
        curve(0) = v0
        step = 1
        do
            read(unit,'(a)',iostat=ios) row
            if (ios == iostat_end) exit
            if (ios /= 0) error stop 'Could not read forcing record'
            read(row,*,iostat=ios) t1,v1
            if (ios /= 0) error stop 'Malformed forcing record'
            if (.not. all(ieee_is_finite([t1,v1])) .or. t1<=t0) error stop 'Nonfinite or unordered forcing sample'
            if (positive .and. v1<=0) error stop 'Nonpositive primary-flow sample'

        !   Interpolate all time steps between the current pair of measurements.
            do while (step <= steps)
                t = step*dt
                if (t > t1) exit
                curve(step) = v0+(v1-v0)*(t-t0)/(t1-t0)
                step = step+1
            end do
            t0=t1; v0=v1
        end do
        close(unit)
        if (step <= steps) error stop 'Forcing record does not cover transient'

    ! ***********************************************************************************
    end subroutine read_curve

! ***************************************************************************************

    subroutine open_history(path, unit, c)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       open_history
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Selects the history columns for the active hydraulic, chimney
    ! **                    and heat exchanger models.
    ! ***********************************************************************************

    !   Input and output variables
        character(*), intent(in) :: path                        !   History file
        integer, intent(out) :: unit                            !   Connected CSV unit
        type(case_type), intent(in) :: c                        !   Active output options

    !   Internal variables
        character(256) :: extra_columns
        integer :: j

    ! ***********************************************************************************

    !   Additional columns for the selected circuit and instrument configuration
        extra_columns = ''
        if (c%cooled_return) extra_columns = ',primary_m3_h,inlet_C,T0_C,T1_C,T2_C,T3_C'
        if (c%exchange_loss>0) extra_columns = trim(extra_columns)//',exchange_kg_s,lower_plume_kg_s,lower_probe_kg_s,'// &
            'upper_plume_kg_s,upper_probe_kg_s,mouth_in_C,mouth_sink_W,T0_plume_C,T1_plume_C,T2_plume_C'
        if (allocated(c%mouth_curve) .and. c%exchange_loss<=0) extra_columns = trim(extra_columns)//',mouth_in_C,mouth_sink_W'
        open (newunit=unit, file=path, status='replace', action='write')
        write (unit, '(a)', advance='no') &
            'time_s,power_W,sink_W,head_Pa,buoyancy_Pa,return_dp_Pa,core_kg_s,pump_kg_s,flap_kg_s,'// &
            'pool_C,outlet_C,max_water_C,max_wall_C,max_fuel_C,min_Re,mass_error_kg_s,momentum_error_Pa,'// &
            'energy_error_W,net_input_J,stored_J'//trim(extra_columns)
        if (c%exchange_loss>0) then
            write(unit,'(a)',advance='no') ',chimney_height_m,takeoff_height_m'
            do j=1,c%n
                write(unit,'(a,i0,a,i0,a)',advance='no') ',plume_cell_',j,'_C,probe_cell_',j,'_C'
            end do
            do j=1,c%n
                write(unit,'(a,i0,a)',advance='no') ',core_bulk_cell_',j,'_C'
            end do
            write(unit,'(a)',advance='no') ',pumped_return_C'
        end if
        if (c%secondary_kg_s>0) write(unit,'(a)',advance='no') ',hx_primary_in_C,hx_secondary_out_C,hx_W'
        if (c%five_branch) write(unit,'(a)',advance='no') ',outlet_dp_Pa,suction_dp_Pa,lower_kg_s,upper_kg_s'
        write(unit,'()')

    ! ***********************************************************************************
    end subroutine open_history

! ***************************************************************************************

    subroutine write_state(unit, c, split, s)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       write_state
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Converts temperature rises to absolute readings and writes
    ! **                    the branch flows, probe temperatures and balance residuals.
    ! ***********************************************************************************

    !   Input variables
        integer, intent(in) :: unit                             !   History file unit
        type(case_type), intent(in) :: c                        !   Case and sensor options
        type(channel_split), intent(in) :: split                !   Channel weights [-]
        type(state_type), intent(in) :: s                       !   Accepted state

    !   Internal variables
        integer :: n
        real(dp) :: probes(merge(6,0,c%cooled_return))          !   Primary flow [m^3/h] and inlet, T0-T3 [deg C]
        real(dp) :: streams(merge(10,merge(2,0,allocated(c%mouth_curve)),c%exchange_loss>0)), lo(2), hi(2), mouth
        real(dp) :: profile(merge(2+2*c%n,0,c%exchange_loss>0))  !   Chimney heights [m] and lane profiles [deg C]
        real(dp) :: core_return(merge(c%n+1,0,c%exchange_loss>0))  !   Bulk core and pumped return [deg C]
        real(dp) :: core_top, z, lower, hx_output(merge(3,0,c%secondary_kg_s>0))
        real(dp) :: branches(merge(4,0,c%five_branch))          !   Junction pressures [Pa] and riser flows [kg/s]
        integer :: i, j

    ! ***********************************************************************************

        n = c%n
        associate (temp => s%temperature)
            if (c%cooled_return) then

            !   Flow-weighted mixing of the two channel outlets at nodes n and 2*n
                core_top = dot_product(split%flow, temp(n:2*n:n))
                probes(1) = s%flow(pump)*3600/c%rho
                probes(2) = c%inlet + ((s%flow(pump)*(1-c%bleed_fraction)-max(0._dp,-s%flow(flap)))*temp(7*n+2) &
                    + max(0._dp,s%flow(flap))*temp(7*n+1))/s%flow(core)
                probes(3) = c%inlet + core_top
                do i = 1, 2
                    z = (i-.5_dp)*n/(c%height-c%core_length)
                    j = min(floor(z), n-1)
                    lower = core_top
                    if (j > 0) lower = temp(6*n+j)
                    probes(3+i) = c%inlet + lower + (z-j)*(temp(6*n+j+1)-lower)
                end do
                probes(6) = c%inlet + temp(7*n)
                if (c%exchange_loss>0) then

                !   Lane temperatures at cell centers and channel discharge by elevation
                    profile(1) = c%height-c%core_length
                    profile(2) = profile(1)*c%takeoff_cell/n
                    profile(3::2) = c%inlet+temp(6*n+1:7*n)
                    profile(4::2) = c%inlet+temp(7*n+3:8*n+2)
                    core_return(:n) = c%inlet+split%flow(1)*temp(:n)+split%flow(2)*temp(n+1:2*n)
                    core_return(n+1) = c%inlet+temp(7*n+2)
                    lo = lane_flows(s%flow(core),s%exchange)
                    hi = lane_flows(s%flow(flap)-c%bleed_fraction*s%flow(pump),s%exchange)
                    mouth = temp(7*n+1)
                    if (allocated(c%mouth_curve)) mouth = c%mouth_curve(nint(s%time/c%dt))-c%inlet
                    streams(:7) = [s%exchange,lo,hi,c%inlet+mouth,s%mouth_sink]

                !   Probe-side and plume readings at 0, 0.5 and 1.5 m above the core
                !   The fractional cell coordinate z-j weights the upper face.
                    do i=0,2
                        z = max(0._dp,i-.5_dp)*n/(c%height-c%core_length)
                        j = min(floor(z),n-1)
                        probes(3+i) = c%inlet+(1-(z-j))*face(2,j)+(z-j)*face(2,j+1)
                        streams(8+i) = c%inlet+(1-(z-j))*face(1,j)+(z-j)*face(1,j+1)
                    end do
                    probes(6) = c%inlet+face(2,n)
                else if (allocated(c%mouth_curve)) then
                    streams = [c%mouth_curve(nint(s%time/c%dt)),s%mouth_sink]
                    if (s%flow(flap)<c%bleed_fraction*s%flow(pump)) probes(6) = streams(1)
                end if
            end if

        !   Heat exchanger inlet, secondary outlet and heat removal rate
            if (c%secondary_kg_s>0) then
                hx_output(1) = c%inlet + temp(6*n+c%takeoff_cell)
                if (c%exchange_loss>0) hx_output(1) = .5_dp*(hx_output(1)+c%inlet+temp(7*n+2+c%takeoff_cell))
                hx_output(2:) = [c%tower+s%hx_power/(c%secondary_kg_s*c%cp),s%hx_power]
            end if
            if (c%five_branch) branches = [s%outlet_dp, s%suction_dp, s%flow(core), s%flow(core)-s%flow(pump)]
            write (unit, '(*(es23.15e3,:,","))') s%time, s%power, s%sink, s%pump_head, s%buoyancy, s%return_dp, s%flow, &
                c%inlet + temp(7*n+1), c%inlet + dot_product(split%flow, temp(n:2*n:n)), c%inlet + maxval(temp(:2*n)), &
                c%inlet + maxval(temp(2*n+1:4*n)), c%inlet + maxval(temp(4*n+1:6*n)), s%min_re, &
                abs(s%flow(core) - s%flow(pump) - s%flow(flap) + c%bleed_fraction*s%flow(pump)), &
                s%momentum_error, s%energy_error, s%net_input, s%stored, probes, streams, profile, core_return, hx_output, branches
        end associate

    !   Internal procedures
    contains

    ! ***********************************************************************************

        real(dp) function face(lane, level) result(value)
        ! *******************************************************************************
        !           * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
        ! **  FUNCTION:         face
        ! **  VERSION:          Fortran 2008
        ! *******************************************************************************
        ! **  DESCRIPTION:      Returns the upstream temperature rise at a chimney face
        ! **                    [K]. At core top a descending stream turns into the
        ! **                    plume.
        ! *******************************************************************************

        !   Input variables
            integer, intent(in) :: lane, level                  !   Lane (1 plume, 2 probe) and face (0:n)

        !   Internal variables
            integer :: offset
            real(dp) :: rate, turn                              !   Signed lane flow and bottom turn [kg/s]

        ! *******************************************************************************

            offset = merge(6*n,7*n+2,lane==1)
            rate = merge(lo(lane),hi(lane),level<c%takeoff_cell)
            if (level==0 .and. rate>=0) then
                value = core_top
                if (lane==1) then
                    turn = max(0._dp,-lo(2))
                    value = (s%flow(core)*core_top+turn*s%temperature(7*n+3))/(s%flow(core)+turn)
                end if
            else if (level==n .and. rate<0) then
                value = mouth
            else

            !   Flow reversal switches the upstream sample without changing stored temperatures.
                value = s%temperature(offset+level+merge(1,0,rate<0))
            end if

        ! *******************************************************************************
        end function face

    ! ***********************************************************************************
    end subroutine write_state

end module network_case_io
