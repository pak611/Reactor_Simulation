module network_model_types

! ***************************************************************************************
!               * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
! **  MODULE:           network_model_types
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Defines the hydraulic branch indices, channel fractions and state
! **                    shared by the transient calculations.
! **
! **  USED MODULES:
! **    iso_fortran_env  Double precision real kind.
! **
! **  MODULE PUBLIC DATA:
! **    dp, core, pump, flap  Real precision and branch indices.
! **    case_type             Operating conditions, geometry and boundary data.
! **    channel_split         Area, flow and power fractions for the two channels.
! **    state_type            Flow, temperature and balance data at one time level.
! **
! **  MODULE PUBLIC FUNCTIONS:
! **    split_channels  Partitions the area, mass flow and heat source.
! **    replay_open     Tests the specified mechanical release time.
! **
! **  REFERENCES:
! **    1.              docs/mp1-method.md
! **    2.              cases/mp1/pump_trip.nml
! ***************************************************************************************

!   Used modules
    use iso_fortran_env, only: dp => real64

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public procedures and data
    public :: dp, core, pump, flap, case_type, channel_split, state_type, split_channels, replay_open

!   Branch indices for flow, inertance and loss arrays
    integer, parameter :: core = 1, pump = 2, flap = 3

!   Geometry, operating point and thermal properties
    type :: case_type
        real(dp) :: power0, flow0, head0, inlet                 !   [W], [kg/s], [Pa], [deg C]
        real(dp) :: height, core_length, core_area, dh, riser_area, pool_volume  !   [m], [m], [m^2], [m], [m^2], [m^3]
        real(dp) :: pump_length, pump_area, flap_length, flap_area  !   [m], [m^2], [m], [m^2]
        real(dp) :: shared_loss_fraction, flap_loss, cracking_pa  !   [-], [Pa/(kg/s)^2], [Pa]
        real(dp) :: rho, cp, nu, conductivity, beta             !   [kg/m^3], [J/(kg K)], [m^2/s], [W/(m K)], [1/K]
        real(dp) :: fuel_capacity, wall_capacity, fuel_wall_ua, film_factor  !   [J/K], [J/K], [W/K], [-]
        real(dp) :: hot_fraction, hot_power_factor, hot_flow_factor, axial_shape, decay_fraction  !   Channel and source factors [-]
        real(dp) :: rundown, rod_start, rod_end, duration, dt   !   [s]
        real(dp) :: pool0, tower, return_volume, secondary_stop  !   [deg C], [deg C], [m^3], [s]
        real(dp) :: secondary_floor                             !   Hypothetical residual secondary capacity fraction [-]
        real(dp) :: secondary_kg_s                              !   Positive: continuously pumped counterflow HX [kg/s]
        real(dp) :: bleed_fraction, imposed_open_s              !   Pump bypass [-], mechanical-opening diagnostic [s]
        real(dp) :: exchange_loss                               !   Loss coefficient per lane; zero disables exchange [-]
        real(dp), allocatable :: mouth_curve(:)                 !   Optional incoming mouth temperatures [deg C], index 0:steps
        real(dp), allocatable :: primary_curve(:)               !   Measured primary-branch replay [kg/s], index 0:steps
        integer :: takeoff_cell                                 !   Side extraction face; n denotes the legacy top outlet
        integer :: n, steps                                     !   Cells per axial column, physical time steps
        logical :: stuck, hold, inertial_rundown, cooled_return
        logical :: five_branch = .false.                        !   Separate core and chimney momentum balances
        real(dp) :: chimney_loss = 1                            !   Bulk chimney loss coefficient [-]
    end type case_type

!   Hot channel and remaining core
    type :: channel_split
        real(dp) :: area(2), flow(2), power(2)                  !   Hot and remaining channel fractions [-]
    end type channel_split

!   Transient state, provisional until the coupled solution converges
    type :: state_type
        real(dp) :: time = 0, power, sink                       !   [s], [W], [W]
        real(dp) :: pump_head, buoyancy, return_dp              !   [Pa]; return_dp = pool minus core inlet
        real(dp) :: outlet_dp, suction_dp                       !   Five-branch reduced pressures relative to inlet [Pa]
        real(dp) :: flow(3), min_re                             !   [kg/s] in core, pumped and passive return; minimum Re
        real(dp) :: momentum_error, energy_error = 0            !   [Pa], [W]
        real(dp) :: net_input = 0, stored = 0                   !   [J], relative to the pre-trip state
        real(dp) :: exchange = 0, mouth_sink = 0                !   Internal circulation [kg/s], boundary heat removal [W]
        real(dp) :: hx_power = 0                                !   Heat transferred from primary to secondary [W]

    !   Node order: water, walls, fuel, plume, pool, optional return and probe lane.
        real(dp), allocatable :: temperature(:)                 !   Temperature rise above initial inlet [K]
    end type state_type

!   Module subroutines and functions
contains

! ***************************************************************************************

    pure logical function replay_open(c, time)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  FUNCTION:         replay_open
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Returns true after mechanical release in a transient replay.
    ! **                    The release specifies valve position, not flow.
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Mechanical release schedule
        real(dp), intent(in) :: time                            !   Time since trip [s]

    ! ***********************************************************************************

        replay_open = c%imposed_open_s >= 0 .and. time > c%imposed_open_s .and. .not. c%hold

    ! ***********************************************************************************
    end function replay_open

! ***************************************************************************************

    pure function split_channels(c) result(split)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  FUNCTION:         split_channels
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Assigns each hot-channel fraction to channel 1 and the
    ! **                    balance to channel 2.
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Hot-channel factors

    !   Output variables
        type(channel_split) :: split                            !   Hot and remaining channel fractions [-]

    ! ***********************************************************************************

    !   Each pair of fractions sums to unity.
        split%area = [c%hot_fraction, 1 - c%hot_fraction]
        split%flow = [c%hot_fraction*c%hot_flow_factor, 1 - c%hot_fraction*c%hot_flow_factor]
        split%power = [c%hot_fraction*c%hot_power_factor, 1 - c%hot_fraction*c%hot_power_factor]

    ! ***********************************************************************************
    end function split_channels

end module network_model_types
