module symplecf_kinds_mod
    use, intrinsic :: iso_fortran_env, only: &
        sp => real32, & ! single precision, range: -3.40282347E+38 to 3.40282347E+38, smallest positive: 1.17549435E-38
        dp => real64, & ! double precision, range: -1.7976931348623157E+308 to 1.7976931348623157E+308, smallest positive: 2.2250738585072014E-308
        qp => real128,& ! quad precision
        i1 => int8, &   ! 1 byte integer, range: -128 to 127
        i2 => int16, &  ! 2 byte integer, range: -32768 to 32767
        i4 => int32, &  ! 4 byte integer, range: -2147483648 to 2147483647
        i8 => int64     ! 8 byte integer, range: -9223372036854775808 to 9223372036854775807

    type :: clock_time !> A benchmark time class
        integer(i4) :: time_at_start
        integer(i4) :: time_at_stop
        real(dp) :: elapsed
        real(dp) :: time_rate
    contains
        procedure :: get_now => get_system_time
        procedure :: start   => start_time_count
        procedure ::  stop   =>  stop_time_count
        procedure :: total   => elapsed_time
    endtype

public :: clock_time

contains

subroutine start_time_count( this )
    class(clock_time) , intent(inout) :: this
    integer(i4) :: rate
    call system_clock(count_rate=rate)
    this%time_rate = real(rate,dp)
    call system_clock(count=this%time_at_start)
end subroutine

subroutine stop_time_count( this )
    class(clock_time) , intent(inout) :: this    
    call system_clock(count=this%time_at_stop)
    this%elapsed = real( this%time_at_stop - this%time_at_start , dp ) / this%time_rate
end subroutine

function elapsed_time( this ) result( elapsed_seconds )
    class(clock_time) , intent(in) :: this
    real(dp) :: elapsed_seconds
    elapsed_seconds = real( this%time_at_stop - this%time_at_start , dp ) / this%time_rate
end function

function get_system_time( this ) result( now_time )
    class(clock_time) , intent(inout) :: this
    integer(i4) :: now_time
    call system_clock(count=now_time)
end function get_system_time

end module symplecf_kinds_mod