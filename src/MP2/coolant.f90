module mp2_coolant

! ***************************************************************************************
!                           * *  MP2 - STEADY HOT CHANNEL  * *
! **  MODULE:           mp2_coolant
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Calculates coolant heating, local saturation and cladding surface
! **                    temperature in a square rod array.
! **
! **  USED MODULES:
! **    mp2_model_types  Rod, coolant and axial station data.
! **    mp2_water        Liquid and saturation properties.
! **
! **  MODULE PUBLIC SUBROUTINES:
! **    coolant_station  Evaluates the local wall temperature margin.
! **
! **  MODULE PUBLIC FUNCTIONS:
! **    flow_area           Returns the open area per rod.
! **    hydraulic_diameter  Returns the coolant hydraulic diameter.
! **
! **  REFERENCES:
! **    1.              Todreas and Kazimi, Nuclear Systems I, 3rd ed., sections 10.5.1.1
! **                    and 14.5.1.
! **    2.              docs/mp2-method.md, square-bundle convection and applicability.
! ***************************************************************************************

!   Used modules
    use mp2_model_types, only: dp, pi, channel_case, station
    use mp2_water, only: liquid_state, saturated_state

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public procedures
    public :: flow_area, hydraulic_diameter, coolant_station

!   Module subroutines and functions
contains

! ***************************************************************************************

    pure function flow_area(c) result(area)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  FUNCTION:         flow_area
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Subtracts the cladding cross section from the square lattice
    ! **                    cell area.
    ! ***********************************************************************************

    !   Input variables
        type(channel_case), intent(in) :: c                     !   Lattice pitch and cladding diameter

    !   Output variables
        real(dp) :: area                                        !   Coolant area per rod [m^2]

    ! ***********************************************************************************

        area = c%pitch_m**2 - pi*c%od_m**2/4

    ! ***********************************************************************************
    end function

! ***************************************************************************************

    pure function hydraulic_diameter(c) result(diameter)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  FUNCTION:         hydraulic_diameter
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Calculates four times the open area divided by the wetted
    ! **                    perimeter of one rod.
    ! ***********************************************************************************

    !   Input variables
        type(channel_case), intent(in) :: c                     !   Rod cell geometry

    !   Output variables
        real(dp) :: diameter                                    !   Hydraulic diameter [m]

    ! ***********************************************************************************

        diameter = 4*flow_area(c)/(pi*c%od_m)

    ! ***********************************************************************************
    end function

! ***************************************************************************************

    subroutine coolant_station(c, z, peak, inlet_h, s)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  SUBROUTINE:       coolant_station
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Integrates upstream heating and evaluates local pressure,
    ! **                    water properties and the single-phase wall margin.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    saturated_state, liquid_state
    ! ***********************************************************************************

    !   Input variables
        type(channel_case), intent(in) :: c                     !   Rod and coolant conditions
        real(dp), intent(in) :: z, peak, inlet_h                !   Elevation [m], peak [W/m], inlet enthalpy [J/kg]

    !   Output variables
        type(station), intent(out) :: s                         !   Local coolant and outer wall results

    !   Internal variables
    !   Angle [rad], rod flow [kg/s], hydraulic diameter [m], cp [J/(kg K)], mu [Pa s], k [W/(m K)], Pr
    !   and Nu [-], hf and hg [J/kg]
        real(dp) :: angle, rate, dh, cp, mu, k, pr, nu, hf, hg

    ! ***********************************************************************************

    !   Integrated half-sine heating from the inlet to elevation z
        angle = pi*z/c%length_m
        rate = c%mass_flux*flow_area(c)
        dh = hydraulic_diameter(c)
        s%z = z
        s%linear_heat = peak*sin(angle)
        if (z >= c%length_m) s%linear_heat = 0
        s%flux = s%linear_heat/(pi*c%od_m)
        s%enthalpy = inlet_h + peak*c%length_m/(pi*rate)*(1-cos(angle))

    !   Hydrostatic pressure referenced to the depth of the heat flux peak
        s%pressure = 101325._dp + 990._dp*9.80665_dp*(c%peak_depth_m + c%length_m/2-z) + c%pressure_offset_pa
        call saturated_state(s%pressure,s%saturation,hf,hg)
        s%quality = (s%enthalpy-hf)/(hg-hf)

    !   Liquid properties at the local bulk enthalpy
        call liquid_state(s%enthalpy,s%bulk,cp,mu,k)
        s%re = c%mass_flux*dh/mu
        pr = cp*mu/k

    !   Weisman square-bundle correction to turbulent tube convection
        if (s%re <= 10000 .or. pr <= .7_dp .or. pr >= 100) error stop 'MP2 turbulent convection outside Re/Pr screen'
        nu = (1.826_dp*c%pitch_m/c%od_m-1.043_dp)*.023_dp*s%re**.8_dp*pr**(1._dp/3)
        s%film_h = c%film_factor*nu*k/dh

    !   Wall reserve after the required 7 K separation from saturation
        s%wall = s%bulk + s%flux/s%film_h
        s%wall_margin = s%saturation-s%wall-7

    ! ***********************************************************************************
    end subroutine

end module
