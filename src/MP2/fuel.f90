module mp2_fuel

! ***************************************************************************************
!                           * *  MP2 - STEADY HOT CHANNEL  * *
! **  MODULE:           mp2_fuel
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Calculates the radial temperature rise from the cladding surface
! **                    to the fuel centerline.
! **
! **  USED MODULES:
! **    mp2_model_types  Precision, pi and rod properties.
! **
! **  MODULE PUBLIC FUNCTIONS:
! **    centerline_temperature  Returns the pellet center temperature.
! **
! **  REFERENCES:
! **    1.              docs/mp2-method.md, cylindrical conduction and gap conductance.
! ***************************************************************************************

!   Used modules
    use mp2_model_types, only: dp, pi, channel_case

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public procedures
    public :: centerline_temperature

!   Module subroutines and functions
contains

! ***************************************************************************************

    pure function centerline_temperature(c, wall, linear_heat) result(center)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  FUNCTION:         centerline_temperature
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Adds the cylindrical clad, mean-radius gap and uniformly
    ! **                    heated pellet temperature rises to the outside wall
    ! **                    temperature.
    ! ***********************************************************************************

    !   Input variables
        type(channel_case), intent(in) :: c                     !   Radii, conductivities and gap conductance
        real(dp), intent(in) :: wall, linear_heat               !   Outer wall [deg C] and local heat rate [W/m]

    !   Output and internal variables
        real(dp) :: center, r_clad, r_gap, r_fuel               !   Centerline [deg C] and resistances [m K/W]

    ! ***********************************************************************************

    !   Cylindrical clad, mean-radius gap and uniform fuel heat generation
        r_clad = log(.5_dp*c%od_m/c%clad_inner_radius_m)/(2*pi*c%clad_k)
        r_gap = 1/(pi*(c%fuel_radius_m+c%clad_inner_radius_m)*c%gap_h)
        r_fuel = 1/(4*pi*c%fuel_k)
        center = wall + linear_heat*(r_clad+r_gap+r_fuel)

    ! ***********************************************************************************
    end function

end module
