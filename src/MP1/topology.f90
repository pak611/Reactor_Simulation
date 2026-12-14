module network_topology

! ***************************************************************************************
!               * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
! **  MODULE:           network_topology
! **  VERSION:          Fortran 2008
! ***************************************************************************************
! **  DESCRIPTION:      Assigns signed mass flow rates to the coolant connections used in
! **                    the energy balance.
! **
! **  USED MODULES:
! **    network_model_types  Case data, channel fractions and transient state.
! **
! **  MODULE PUBLIC DATA:
! **    coolant_network  Cell connections, pump suction and bypass data.
! **    through_flow     Ordinary coolant transport.
! **    open_mouth       Exchange with the pool at the chimney mouth.
! **    lane_mixing      Heat transfer between lanes without net mass transfer.
! **
! **  MODULE PUBLIC SUBROUTINES:
! **    route_coolant   Builds the active coolant connections.
! **
! **  MODULE PUBLIC FUNCTIONS:
! **    core_feed       Returns the flow available at the core inlet.
! **    lane_flows      Splits the net flow between chimney lanes.
! **
! **  REFERENCES:
! **    1.              cases/mp1/README.md
! **    2.              docs/mp1-method.md, two-stream chimney hypothesis.
! ***************************************************************************************

!   Used modules
    use network_model_types, only: dp, core, pump, flap, case_type, channel_split

!   All variables must be declared
    implicit none

!   Private subroutines and variables
    private

!   Module public procedures and data
    public :: coolant_network, route_coolant, core_feed, lane_flows, through_flow, open_mouth, lane_mixing

!   Coolant link types
    integer, parameter :: through_flow = 1, open_mouth = 2, lane_mixing = 3

!   Signed connection between two thermal nodes
    type :: coolant_link
        integer :: left, right, kind                            !   Cell indices and transport mode
        real(dp) :: kg_s                                        !   Left to right flow or mixing scale [kg/s]
    end type coolant_link

!   Pump takeoff and active link storage
    type :: coolant_network
        integer :: pool, pumped_return, suction(2), suction_count, count
        real(dp) :: suction_share(2), bypass_kg_s               !   Withdrawal fractions [-] and bypass [kg/s]
        type(coolant_link), allocatable :: links(:)             !   Active entries from 1 through count
    end type coolant_network

!   Module subroutines and functions
contains

! ***************************************************************************************

    pure real(dp) function core_feed(c, pumped, passive) result(flow)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  FUNCTION:         core_feed
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Returns the pumped flow remaining after bypass plus the
    ! **                    signed flap flow [kg/s].
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Pump bypass fraction
        real(dp), intent(in) :: pumped, passive                 !   Pump and flap flows [kg/s]

    ! ***********************************************************************************

        flow = (1-c%bleed_fraction)*pumped + passive

    ! ***********************************************************************************
    end function core_feed

! ***************************************************************************************

    pure function lane_flows(net, exchange) result(lanes)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  FUNCTION:         lane_flows
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Superposes internal circulation on equal shares of the net
    ! **                    axial flow. Positive flow is upward.
    ! ***********************************************************************************

    !   Input variables
        real(dp), intent(in) :: net, exchange                   !   Net axial flow and circulation [kg/s]

    !   Output variables
        real(dp) :: lanes(2)                                    !   Plume and probe-side rates [kg/s]

    ! ***********************************************************************************

        lanes = [.5_dp*net + exchange, .5_dp*net - exchange]

    ! ***********************************************************************************
    end function lane_flows

! ***************************************************************************************

    subroutine route_coolant(c, split, flow, exchange, network)
    ! ***********************************************************************************
    !             * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
    ! **  SUBROUTINE:       route_coolant
    ! **  VERSION:          Fortran 2008
    ! ***********************************************************************************
    ! **  DESCRIPTION:      Builds the connections between water cells from the current
    ! **                    branch flows and chimney circulation.
    ! **
    ! **  CALLED SUBROUTINES:
    ! **    connect
    ! ***********************************************************************************

    !   Input variables
        type(case_type), intent(in) :: c                        !   Takeoff, return and bypass settings
        type(channel_split), intent(in) :: split                !   Core channel fractions [-]
        real(dp), intent(in) :: flow(3), exchange               !   Branch and circulation rates [kg/s]

    !   Input/output variables
        type(coolant_network), intent(inout) :: network         !   Reused link array and withdrawal weights

    !   Internal variables
        integer :: n, j, k, cell, inlet, discharge, plume, probe
        real(dp) :: lower(2), upper(2), upper_net, spill, channel_flow  !   Lane and return flows [kg/s]

    ! ***********************************************************************************

        n = c%n

    !   Indices shared with prepare_energy: for n = 8 the lanes start at 49 and 59.
        plume = 6*n+1
        network%pool = 7*n+1
        network%pumped_return = network%pool+1
        probe = network%pumped_return+1
        network%suction = 0
        network%suction_share = 0
        network%suction_count = 0
        network%bypass_kg_s = c%bleed_fraction*flow(pump)

    !   Above suction, core flow less pump withdrawal equals flap flow less bypass.
        upper_net = flow(flap)-network%bypass_kg_s
        spill = max(0._dp,-flow(flap))
        lower = lane_flows(flow(core),exchange)
        upper = lane_flows(upper_net,exchange)

    !   Maximum link count: 2*n+6 core, one turn, n mixing, 2*(n-1) axial and five return.
        if (allocated(network%links)) then
            if (size(network%links)<5*n+10) deallocate(network%links)
        end if
        if (.not. allocated(network%links)) allocate(network%links(5*n+10))

    !   Reuse the storage; only links(1:count) belong to this iterate.
        network%count = 0

        do k = 1, 2
            inlet = (k-1)*n+1
            discharge = k*n

        !   Core flow partition between the hot and remaining channels
            channel_flow = flow(core)*split%flow(k)
            if (c%cooled_return) then
                call connect(network%pumped_return,inlet,(flow(pump)-network%bypass_kg_s-spill)*split%flow(k))
                call connect(network%pool,inlet,max(0._dp,flow(flap))*split%flow(k))
            else
                call connect(network%pool,inlet,channel_flow)
            end if
            do cell = inlet, discharge-1
                call connect(cell,cell+1,channel_flow)
            end do
            if (c%exchange_loss>0) then

            !   Upward probe flow takes part of the discharge. The balance enters the plume.
                call connect(discharge,probe,max(lower(2),0._dp)*split%flow(k))
                call connect(discharge,plume,(flow(core)-max(lower(2),0._dp))*split%flow(k))
            else
                call connect(discharge,plume,channel_flow)
            end if
        end do

        if (c%exchange_loss>0) then

        !   At reversal the descending probe stream turns into the plume above the core.
            call connect(probe,plume,max(-lower(2),0._dp))
            do j = 0, n-1

            !   Each level has a mixing link. The uppermost level has no axial neighbor above.
                call connect(plume+j,probe+j,exchange,lane_mixing)
                if (j==n-1) exit
                call connect(plume+j,plume+j+1,merge(lower(1),upper(1),j+1<c%takeoff_cell))
                call connect(probe+j,probe+j+1,merge(lower(2),upper(2),j+1<c%takeoff_cell))
            end do
        else
            do j = 0, n-2
                call connect(plume+j,plume+j+1,merge(flow(core),upper_net,j+1<c%takeoff_cell))
            end do
        end if

        if (.not. c%cooled_return) then
            call connect(plume+n-1,network%pool,flow(core))
        else
            network%suction_count = 1
            network%suction(1) = plume+c%takeoff_cell-1
            if (c%exchange_loss>0) then
                network%suction_count = 2
                network%suction(2) = probe+c%takeoff_cell-1

            !   Equal withdrawal from both lanes at the side takeoff
                network%suction_share = [.5_dp,.5_dp]
                call connect(plume+n-1,network%pool,upper(1),open_mouth)
                call connect(probe+n-1,network%pool,upper(2),open_mouth)
            else
                network%suction_share(1) = 1
                call connect(plume+n-1,network%pool,upper_net,open_mouth)
            end if
            do k = 1, network%suction_count
                call connect(network%suction(k),network%pumped_return,flow(pump)*network%suction_share(k))
            end do
            call connect(network%pumped_return,network%pool,network%bypass_kg_s+spill)
        end if

    !   Internal procedures
    contains

    ! ***********************************************************************************

        subroutine connect(left, right, kg_s, kind)
        ! *******************************************************************************
        !           * *  ETRR-2 / MP1 - PUMP TRIP AND NATURAL CIRCULATION  * *
        ! **  SUBROUTINE:       connect
        ! **  VERSION:          Fortran 2008
        ! *******************************************************************************
        ! **  DESCRIPTION:      Appends a link to the current network. The default link
        ! **                    transports water between cells.
        ! *******************************************************************************

        !   Input variables
            integer, intent(in) :: left, right                  !   Cell indices in the temperature vector
            real(dp), intent(in) :: kg_s                        !   Signed flow or mixing scale [kg/s]
            integer, optional, intent(in) :: kind               !   Transport mode; default through_flow

        ! *******************************************************************************

            network%count = network%count+1

        !   The new link defaults to ordinary advection.
            associate (link => network%links(network%count))
                link = coolant_link(left,right,through_flow,kg_s)
                if (present(kind)) link%kind = kind
            end associate

        ! *******************************************************************************
        end subroutine connect

    ! ***********************************************************************************
    end subroutine route_coolant

end module network_topology
