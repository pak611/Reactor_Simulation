module mp2_model_types

! ***************************************************************************************
!                           * *  MP2 - STEADY HOT CHANNEL  * *
! **  MODULE:           mp2_model_types
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Defines the rod and coolant data for the steady hot-channel
! **                    calculation.
! **
! **  USED MODULES:
! **    iso_fortran_env  Double precision real kind.
! **
! **  MODULE PUBLIC DATA:
! **    dp, pi          Real precision and circle constant.
! **    channel_case    Rod dimensions, material properties and operating conditions.
! **    station         Coolant and fuel results at one elevation.
! **
! **  REFERENCES:
! **    1.              cases/mp2/hot_channel.nml
! **    2.              docs/mp2-method.md
! ***************************************************************************************

!   Used modules
    use iso_fortran_env, only: real64

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public data
    public :: dp, pi, channel_case, station

!   Real precision and numerical constants
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1._dp)

!   Single-rod cell and operating conditions
    type :: channel_case
        integer :: intervals                                    !   Even interval count includes the midpoint
        real(dp) :: length_m, pitch_m, od_m, clad_inner_radius_m, fuel_radius_m  !   Rod and lattice dimensions [m]
        real(dp) :: peak_w_m, mass_flux, inlet_c, peak_depth_m, pressure_offset_pa  !   [W/m], [kg/(m^2 s)], [deg C], [m], [Pa]
        real(dp) :: film_factor, clad_k, fuel_k, gap_h          !   Film factor [-], k [W/(m K)], gap h [W/(m^2 K)]
    end type

!   Axial station data, with pressure on an absolute basis
    type :: station
    !   Elevation [m], linear heat [W/m], flux [W/m^2], pressure [Pa], saturation [deg C], enthalpy
    !   [J/kg], quality [-] and bulk [deg C]
        real(dp) :: z, linear_heat, flux, pressure, saturation, enthalpy, quality, bulk
        real(dp) :: re, film_h, wall, center, wall_margin       !   [-], [W/(m^2 K)], [deg C], [deg C], [K]
    end type

end module
