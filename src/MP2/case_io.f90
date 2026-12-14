module mp2_case_io

! ***************************************************************************************
!                           * *  MP2 - STEADY HOT CHANNEL  * *
! **  MODULE:           mp2_case_io
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Reads the hot-channel inputs and writes the axial profile and
! **                    limiting conditions.
! **
! **  USED MODULES:
! **    ieee_arithmetic  Finite value checks.
! **    mp2_model_types  Rod, coolant and axial station data.
! **
! **  MODULE PUBLIC SUBROUTINES:
! **    read_case       Reads and checks the base case and overrides.
! **    write_results   Exports the profile and limiting stations.
! **
! **  REFERENCES:
! **    1.              cases/mp2/hot_channel.nml
! **    2.              docs/mp2-method.md, output quantities and screening criteria.
! ***************************************************************************************

!   Used modules
    use ieee_arithmetic, only: ieee_is_finite
    use mp2_model_types, only: dp, channel_case, station

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public procedures
    public :: read_case, write_results

!   Module subroutines and functions
contains

! ***************************************************************************************

    subroutine read_case(path, overrides, c)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  SUBROUTINE:       read_case
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Applies the optional hot_channel namelist over the base
    ! **                    values and checks the rod and coolant inputs.
    ! ***********************************************************************************

    !   Input variables
        character(*), intent(in) :: path, overrides             !   Base file and optional override file

    !   Output variables
        type(channel_case), intent(out) :: c                    !   Validated rod and coolant inputs

    !   Internal variables
        integer :: intervals, unit                              !   Axial interval count and namelist unit
        real(dp) :: length_m, pitch_m, od_m, clad_inner_radius_m, fuel_radius_m, peak_w_m, mass_flux, inlet_c
        real(dp) :: peak_depth_m, pressure_offset_pa, film_factor, clad_k, fuel_k, gap_h

    !   Hot-channel namelist
        namelist /hot_channel/ intervals, length_m, pitch_m, od_m, clad_inner_radius_m, fuel_radius_m, peak_w_m, &
            mass_flux, inlet_c, peak_depth_m, pressure_offset_pa, film_factor, clad_k, fuel_k, gap_h

    ! ***********************************************************************************

    !   Default pressure offset and sentinels for required inputs
        intervals = -1
        length_m = -1; pitch_m = -1; od_m = -1; clad_inner_radius_m = -1; fuel_radius_m = -1
        peak_w_m = -1; mass_flux = -1; inlet_c = -1; peak_depth_m = -1; pressure_offset_pa = 0
        film_factor = -1; clad_k = -1; fuel_k = -1; gap_h = -1
        open(newunit=unit,file=path,status='old',action='read')
        read(unit,nml=hot_channel)
        close(unit)

    !   An override replaces only the specified namelist values.
        if (len_trim(overrides)>0) then
            open(newunit=unit,file=overrides,status='old',action='read')
            read(unit,nml=hot_channel)
            close(unit)
        end if

    !   Property, geometry and correlation limits
        if (.not.all(ieee_is_finite([length_m,pitch_m,od_m,clad_inner_radius_m,fuel_radius_m,peak_w_m,mass_flux, &
                inlet_c,peak_depth_m,pressure_offset_pa,film_factor,clad_k,fuel_k,gap_h]))) error stop 'Nonfinite MP2 input'
        if (intervals<4 .or. mod(intervals,2)/=0) error stop 'MP2 needs an even axial mesh including the heat-flux peak'
        if (min(length_m,pitch_m,od_m,fuel_radius_m,mass_flux,film_factor,clad_k,fuel_k,gap_h)<=0 .or. peak_w_m<0) &
            error stop 'Invalid MP2 dimensions, flow, power or thermal properties'
        if (fuel_radius_m>=clad_inner_radius_m .or. clad_inner_radius_m>=od_m/2 .or. peak_depth_m<=length_m/2) &
            error stop 'Invalid concentric rod geometry or unsubmerged outlet'
        if (pitch_m/od_m<1.1_dp .or. pitch_m/od_m>1.3_dp) error stop 'MP2 square-lattice pitch/OD outside correlation range'
        c = channel_case(intervals,length_m,pitch_m,od_m,clad_inner_radius_m,fuel_radius_m,peak_w_m,mass_flux,inlet_c, &
            peak_depth_m,pressure_offset_pa,film_factor,clad_k,fuel_k,gap_h)

    ! ***********************************************************************************
    end subroutine

! ***************************************************************************************

    subroutine write_results(prefix, profile, dh, energy_error, thermal_bound, criterion, limiting_z)
    ! ***********************************************************************************
    !                         * *  MP2 - STEADY HOT CHANNEL  * *
    ! **  SUBROUTINE:       write_results
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Reports the limiting stations and the CHF required for a
    ! **                    ratio of two. Available CHF is not calculated.
    ! ***********************************************************************************

    !   Input variables
        character(*), intent(in) :: prefix, criterion           !   Output prefix and limiting thermal criterion
        type(station), intent(in) :: profile(:)                 !   Station data at the specified heat rate
        real(dp), intent(in) :: dh, energy_error, thermal_bound, limiting_z  !   [m], [W], [W/m], [m]

    !   Internal variables
        integer :: unit, i, iw, it, ifuel                       !   CSV unit and station indices

    ! ***********************************************************************************

    !   Locations of minimum wall margin, peak wall temperature and peak fuel temperature
        iw = minloc(profile%wall_margin,dim=1)
        it = maxloc(profile%wall,dim=1)
        ifuel = maxloc(profile%center,dim=1)

    !   Axial profile and required CHF at twice the imposed heat flux
        open(newunit=unit,file=prefix//'_profile.csv',status='replace',action='write')
        write(unit,'(a)') 'z_m,qprime_W_m,qflux_W_m2,p_abs_Pa,tsat_C,bulk_h_J_kg,equilibrium_quality,bulk_C,'// &
            'Re,film_W_m2K,wall_C,center_C,wall_margin_K,fuel_margin_K,required_CHF_W_m2,z_over_Dh,wall_below_sat'
        do i=1,size(profile)
            associate(s=>profile(i))
                write(unit,'(16(es23.15e3,","),l1)') s%z,s%linear_heat,s%flux,s%pressure,s%saturation,s%enthalpy, &
                    s%quality,s%bulk,s%re,s%film_h,s%wall,s%center,s%wall_margin,1600-s%center,2*s%flux,s%z/dh,s%wall<s%saturation
            end associate
        end do
        close(unit)

    !   Thermal power bound and independent CHF status
        open(newunit=unit,file=prefix//'_summary.csv',status='replace',action='write')
        write(unit,'(a)') 'peak_qprime_W_m,min_wall_margin_K,wall_margin_z_m,max_wall_C,max_wall_z_m,max_center_C,'// &
            'max_center_z_m,min_fuel_margin_K,peak_required_CHF_W_m2,energy_error_W,thermal_bound_W_m,'// &
            'thermal_limit_z_m,limit_z_over_Dh,thermal_limiter,CHF_status,wall_below_sat_everywhere'
        write(unit,'(13(es23.15e3,","),a,",NOT_EVALUATED,",l1)') maxval(profile%linear_heat),profile(iw)%wall_margin, &
            profile(iw)%z,profile(it)%wall,profile(it)%z,profile(ifuel)%center,profile(ifuel)%z,1600-profile(ifuel)%center, &
            2*maxval(profile%flux),energy_error,thermal_bound,limiting_z,limiting_z/dh,trim(criterion), &
            all(profile%wall<profile%saturation)
        close(unit)
        write(*,'(a,": wall margin ",f7.2," K; centerline ",f8.1," C; thermal-only bound ",f7.2," kW/m (",a,")")') &
            prefix,profile(iw)%wall_margin,profile(ifuel)%center,thermal_bound/1000,trim(criterion)
        if (any(profile%wall>=profile%saturation)) &
            write(*,'(a)') 'Wall reaches saturation: temperatures there are single-phase extrapolations.'
        write(*,'(a)') 'CHFR not evaluated: no verified low-pressure bundle CHF model supplied.'

    ! ***********************************************************************************
    end subroutine

end module
