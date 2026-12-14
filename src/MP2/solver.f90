module mp2_solver

! ***************************************************************************************
!                           * *  MP2 - STEADY HOT CHANNEL  * *
! **  MODULE:           mp2_solver
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Evaluates the axial temperature profile and finds the peak linear
! **                    heat rate limited by wall or fuel temperature.
! **
! **  USED MODULES:
! **    mp2_model_types  Rod, coolant and axial station data.
! **    mp2_water        Liquid and saturation properties.
! **    mp2_coolant      Coolant and cladding surface temperatures.
! **    mp2_fuel         Radial temperature distribution.
! **    mp2_case_io      Case input, profile and summary output.
! **
! **  MODULE PUBLIC SUBROUTINES:
! **    run_hot_channel  Solves the specified rod case and thermal limit.
! **
! **  REFERENCES:
! **    1.              docs/mp2-method.md, thermal power search and limits of the CHF
! **                    screen.
! ***************************************************************************************

!   Used modules
    use mp2_model_types, only: dp, pi, channel_case, station
    use mp2_water, only: inlet_enthalpy, max_bulk_c
    use mp2_coolant, only: coolant_station, flow_area, hydraulic_diameter
    use mp2_fuel, only: centerline_temperature
    use mp2_case_io, only: read_case, write_results

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public procedures
    public :: run_hot_channel

!   Module subroutines and functions
contains

! ***************************************************************************************

    subroutine profile_at_power(c, peak, inlet_h, profile)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  SUBROUTINE:       profile_at_power
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Evaluates the coolant and fuel temperatures at both ends and
    ! **                    every interior station for a specified peak heat rate.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    coolant_station
    ! ***********************************************************************************

    !   Input variables
        type(channel_case), intent(in) :: c                     !   Rod geometry and coolant conditions
        real(dp), intent(in) :: peak, inlet_h                   !   Peak heat rate [W/m] and inlet enthalpy [J/kg]

    !   Output variables
        type(station), intent(out) :: profile(:)                !   Station results from inlet to outlet

    !   Internal variables
        real(dp) :: z                                           !   Elevation above inlet [m]
        integer :: i

    ! ***********************************************************************************

    !   Include both endpoints and the axial heat flux peak
        do i=1,size(profile)
            z = (real(i-1,dp)/c%intervals)*c%length_m
            call coolant_station(c,z,peak,inlet_h,profile(i))
            profile(i)%center = centerline_temperature(c,profile(i)%wall,profile(i)%linear_heat)
        end do

    ! ***********************************************************************************
    end subroutine

! ***************************************************************************************

    subroutine thermal_limit(c, inlet_h, outlet_sat, bound, criterion, limiting_z)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  SUBROUTINE:       thermal_limit
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Finds the peak linear heat rate at which the first wall or
    ! **                    fuel temperature limit is reached. The bound excludes CHF.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    profile_at_power
    ! ***********************************************************************************

    !   Input variables
        type(channel_case), intent(in) :: c                     !   Rod and coolant inputs
        real(dp), intent(in) :: inlet_h, outlet_sat             !   Inlet enthalpy [J/kg], outlet saturation [deg C]

    !   Output variables
        real(dp), intent(out) :: bound, limiting_z              !   Peak heat rate [W/m] and limiting elevation [m]
        character(*), intent(out) :: criterion                  !   Controlling temperature limit: wall or fuel

    !   Internal variables
        type(station), allocatable :: trial(:)                  !   Profile at the trial heat rate
        real(dp) :: lo, hi, mid, margin, outlet_ceiling         !   Power bracket [W/m], reserve [K], outlet limit [deg C]
        integer :: i, iw, ifuel                                 !   Iteration, wall and fuel station indices

    ! ***********************************************************************************

        allocate(trial(c%intervals+1))
        lo = 0
        outlet_ceiling = min(max_bulk_c-1.e-7_dp,outlet_sat-7)
        if (outlet_ceiling<=c%inlet_c) error stop 'No positive power interval within MP2 inlet/property screens'

    !   Upper bracket from the outlet enthalpy limit and integrated half-sine source
        hi = (inlet_enthalpy(outlet_ceiling)-inlet_h)*c%mass_flux*flow_area(c)*pi/(2*c%length_m)
        call profile_at_power(c,hi,inlet_h,trial)
        if (min(minval(trial%wall_margin),1600-maxval(trial%center))>1.e-8_dp) &
            error stop 'No wall/fuel limit found inside the MP2 liquid property range'

    !   Bisect the peak heat rate using the smaller of the two temperature margins.
        do i=1,55
            mid = (lo+hi)/2
            call profile_at_power(c,mid,inlet_h,trial)
            margin = min(minval(trial%wall_margin),1600-maxval(trial%center))
            if (margin>=0) then
                lo = mid
            else
                hi = mid
            end if
        end do
        bound = lo

    !   Locate the limiting station on the last acceptable profile.
        call profile_at_power(c,bound,inlet_h,trial)
        iw = minloc(trial%wall_margin,dim=1)
        ifuel = maxloc(trial%center,dim=1)
        if (trial(iw)%wall_margin<=1600-trial(ifuel)%center) then
            criterion = 'wall'
            limiting_z = trial(iw)%z
        else
            criterion = 'fuel'
            limiting_z = trial(ifuel)%z
        end if

    ! ***********************************************************************************
    end subroutine

! ***************************************************************************************

    subroutine run_hot_channel(path, prefix, overrides)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  SUBROUTINE:       run_hot_channel
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Checks bulk subcooling and the rod heat balance at the
    ! **                    specified power, then evaluates the thermal limit.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    read_case, profile_at_power, thermal_limit, write_results
    ! ***********************************************************************************

    !   Input variables
        character(*), intent(in) :: path, prefix, overrides     !   Case file, output prefix and override file

    !   Internal variables
        type(channel_case) :: c                                 !   Validated inputs
        type(station), allocatable :: profile(:)                !   Requested operating point
        real(dp) :: inlet_h, bound, limiting_z, residual        !   [J/kg], [W/m], [m], [W]
        character(4) :: criterion                               !   Limiting temperature criterion

    ! ***********************************************************************************

        call read_case(path,overrides,c)
        allocate(profile(c%intervals+1))
        inlet_h = inlet_enthalpy(c%inlet_c)
        call profile_at_power(c,c%peak_w_m,inlet_h,profile)
        if (any(profile%quality>=0) .or. any(profile%bulk>=profile%saturation)) &
            error stop 'MP2 bulk saturation reached; single-phase profile not reportable'

    !   Compare the enthalpy gain with the integrated rod power.
        residual = c%mass_flux*flow_area(c)*(profile(size(profile))%enthalpy-inlet_h)-2*c%peak_w_m*c%length_m/pi
        call thermal_limit(c,inlet_h,profile(size(profile))%saturation,bound,criterion,limiting_z)
        call write_results(prefix,profile,hydraulic_diameter(c),residual,bound,criterion,limiting_z)

    ! ***********************************************************************************
    end subroutine

end module
