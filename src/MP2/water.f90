module mp2_water

! ***************************************************************************************
!                           * *  MP2 - STEADY HOT CHANNEL  * *
! **  MODULE:           mp2_water
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Interpolates liquid and saturation properties within the
! **                    tabulated ranges.
! **
! **  USED MODULES:
! **    mp2_model_types  Double precision real kind.
! **
! **  MODULE PUBLIC DATA:
! **    max_bulk_c      Upper temperature limit of the liquid table [deg C].
! **
! **  MODULE PUBLIC SUBROUTINES:
! **    liquid_state     Returns liquid properties at bulk enthalpy.
! **    saturated_state  Returns saturation properties at local pressure.
! **
! **  MODULE PUBLIC FUNCTIONS:
! **    inlet_enthalpy  Converts inlet temperature to liquid enthalpy.
! **
! **  REFERENCES:
! **    1.              NIST Chemistry WebBook, water at 0.17 MPa and saturation
! **                    properties. See docs/mp2-method.md.
! ***************************************************************************************

!   Used modules
    use mp2_model_types, only: dp

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public procedures and data
    public :: inlet_enthalpy, liquid_state, saturated_state, max_bulk_c

!   Liquid at 0.17 MPa: T [deg C], h [kJ/kg], cp [J/(kg K)], mu [micro-Pa s], k [W/(m K)]
    real(dp), parameter :: t(*) = [20,30,40,50,60,70,80,90,100,110,115]
    real(dp), parameter :: h(*) = [84.0719_dp,125.885_dp,167.677_dp,209.478_dp,251.306_dp,293.179_dp, &
        335.110_dp,377.117_dp,419.218_dp,461.435_dp,482.594_dp]
    real(dp), parameter :: cp(*) = [4183.84_dp,4179.63_dp,4179.25_dp,4181.18_dp,4184.80_dp,4189.92_dp, &
        4196.60_dp,4205.05_dp,4215.52_dp,4228.26_dp,4235.59_dp]
    real(dp), parameter :: mu(*) = [1001.57_dp,797.220_dp,652.737_dp,546.530_dp,466.052_dp,403.566_dp, &
        354.069_dp,314.194_dp,281.601_dp,254.618_dp,242.836_dp]
    real(dp), parameter :: k(*) = [.598053_dp,.614430_dp,.628522_dp,.640657_dp,.651036_dp,.659795_dp, &
        .667031_dp,.672827_dp,.677250_dp,.680363_dp,.681447_dp]
    real(dp), parameter :: max_bulk_c = t(size(t))              !   Upper liquid temperature [deg C]

!   Saturation from 95 to 130 deg C: pressure [MPa absolute] and enthalpies [kJ/kg]
    real(dp), parameter :: ps(*) = [.08460847_dp,.09269760_dp,.1014180_dp,.1108069_dp,.1209031_dp,.1317465_dp, &
        .1433787_dp,.1558426_dp,.1691824_dp,.1834439_dp,.1986744_dp,.2149225_dp,.2322382_dp,.2506730_dp,.2702800_dp]
    real(dp), parameter :: hf(*) = [398.0890_dp,408.6239_dp,419.1662_dp,429.7160_dp,440.2739_dp,450.8401_dp, &
        461.4152_dp,471.9994_dp,482.5933_dp,493.1973_dp,503.8117_dp,514.4371_dp,525.0739_dp,535.7226_dp,546.3836_dp]
    real(dp), parameter :: hg(*) = [2667.614_dp,2671.608_dp,2675.570_dp,2679.497_dp,2683.389_dp,2687.244_dp, &
        2691.061_dp,2694.839_dp,2698.577_dp,2702.273_dp,2705.926_dp,2709.534_dp,2713.097_dp,2716.613_dp,2720.081_dp]

!   Module subroutines and functions
contains

! ***************************************************************************************

    pure subroutine bracket(grid, x, i, fraction)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  SUBROUTINE:       bracket
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Locates the interval containing a value on an increasing
    ! **                    grid. The caller checks the table limits.
    ! ***********************************************************************************

    !   Input variables
        real(dp), intent(in) :: grid(:), x                      !   Ordered grid and interpolation coordinate

    !   Output variables
        integer, intent(out) :: i                               !   Lower bounding index
        real(dp), intent(out) :: fraction                       !   Fraction of the current interval [-]

    ! ***********************************************************************************

    !   The final grid point belongs to the last interval.
        do i = 1, size(grid)-2
            if (x <= grid(i+1)) exit
        end do
        fraction = (x-grid(i))/(grid(i+1)-grid(i))

    ! ***********************************************************************************
    end subroutine

! ***************************************************************************************

    pure function interpolate(values, i, f) result(value)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  FUNCTION:         interpolate
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Interpolates adjacent property values using the fractional
    ! **                    distance from the lower grid point.
    ! ***********************************************************************************

    !   Input variables
        real(dp), intent(in) :: values(:), f                    !   Property table and interval fraction
        integer, intent(in) :: i                                !   Lower bounding index

    !   Output variables
        real(dp) :: value                                       !   Interpolated property in table units

    ! ***********************************************************************************

        value = values(i) + f*(values(i+1)-values(i))

    ! ***********************************************************************************
    end function

! ***************************************************************************************

    function inlet_enthalpy(temp) result(enthalpy)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  FUNCTION:         inlet_enthalpy
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Interpolates liquid enthalpy at the inlet temperature and
    ! **                    converts the tabulated value to J/kg.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    bracket
    ! ***********************************************************************************

    !   Input variables
        real(dp), intent(in) :: temp                            !   Inlet temperature [deg C]

    !   Output and internal variables
        real(dp) :: enthalpy, f                                 !   Liquid enthalpy [J/kg], interval fraction [-]
        integer :: i

    ! ***********************************************************************************

        if (temp < t(1) .or. temp > max_bulk_c) error stop 'MP2 liquid temperature outside property table'
        call bracket(t,temp,i,f)
        enthalpy = 1000*interpolate(h,i,f)

    ! ***********************************************************************************
    end function

! ***************************************************************************************

    subroutine liquid_state(enthalpy, temp, capacity, viscosity, conductivity)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  SUBROUTINE:       liquid_state
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Inverts the liquid enthalpy table and uses the same interval
    ! **                    for the thermal and transport properties.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    bracket
    ! ***********************************************************************************

    !   Input variables
        real(dp), intent(in) :: enthalpy                        !   Bulk enthalpy [J/kg]

    !   Output variables
        real(dp), intent(out) :: temp, capacity, viscosity, conductivity  !   [deg C], [J/(kg K)], [Pa s], [W/(m K)]

    !   Internal variables
        real(dp) :: f
        integer :: i

    ! ***********************************************************************************

        if (enthalpy < 1000*h(1) .or. enthalpy > 1000*h(size(h))) error stop 'MP2 liquid enthalpy outside property table'
        call bracket(h,enthalpy/1000,i,f)
        temp = interpolate(t,i,f)
        capacity = interpolate(cp,i,f)

    !   Convert tabulated viscosity from micro-Pa s to Pa s.
        viscosity = 1.e-6_dp*interpolate(mu,i,f)
        conductivity = interpolate(k,i,f)

    ! ***********************************************************************************
    end subroutine

! ***************************************************************************************

    subroutine saturated_state(pressure, temp, h_liq, h_vap)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  SUBROUTINE:       saturated_state
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Interpolates saturation temperature and liquid and vapor
    ! **                    enthalpies at the local absolute pressure.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    bracket
    ! ***********************************************************************************

    !   Input variables
        real(dp), intent(in) :: pressure                        !   Local absolute pressure [Pa]

    !   Output variables
        real(dp), intent(out) :: temp, h_liq, h_vap             !   Saturation [deg C], liquid and vapor [J/kg]

    !   Internal variables
        real(dp) :: f
        integer :: i

    ! ***********************************************************************************

        if (pressure < 1.e6_dp*ps(1) .or. pressure > 1.e6_dp*ps(size(ps))) error stop 'MP2 saturation pressure outside table'

    !   Pressure grid in MPa; saturation temperature increments of 2.5 K
        call bracket(ps,pressure/1.e6_dp,i,f)
        temp = 95 + 2.5_dp*(i-1+f)
        h_liq = 1000*interpolate(hf,i,f)
        h_vap = 1000*interpolate(hg,i,f)

    ! ***********************************************************************************
    end subroutine

end module
