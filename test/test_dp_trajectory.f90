program test_dp_trajectory
    use symplecf_kinds_mod, only: dp
    use symplecf_mod, only: system_t, tao4_t
    implicit none

    real(dp), parameter :: PI = 3.14159265358979323846_dp
    real(dp), parameter :: th1_0 = 0.5_dp * PI, th2_0 = 0.75_dp * PI
    real(dp), parameter :: p1_0 = 0.0_dp, p2_0 = 0.0_dp
    real(dp), parameter :: DT = 0.002_dp
    real(dp), parameter :: MAX_TIME = 40.0_dp
    real(dp), parameter :: OMEGA_TAO = 50.0_dp

    type(system_t), target :: sys
    type(tao4_t)           :: integ

    real(dp) :: current_time
    integer  :: step, max_steps, traj_unit

    max_steps = int(MAX_TIME / DT)

    open(newunit=traj_unit, file='data/test_dp_trajectory.dat', status='replace')
    write(traj_unit, '(A)') '# t       th1       th2'

    print *, "Running double pendulum trajectory test..."

    call sys%new([th1_0, th2_0], [p1_0, p2_0], d_qH, d_pH)
    call integ%init(sys, DT, OMEGA_TAO)

    current_time = 0.0_dp
    write(traj_unit, '(3F18.8)') current_time, sys%q(1), sys%q(2)

    do step = 1, max_steps
        call integ%step()
        current_time = current_time + DT
        write(traj_unit, '(3F18.8)') current_time, sys%q(1), sys%q(2)
    end do

    call sys%kill()
    close(traj_unit)
    print *, "Done. Saved 'test_dp_trajectory.dat'."

contains

    pure function d_pH(q, p) result(dH)
        real(dp), intent(in) :: q(:), p(:)
        real(dp) :: dH(size(q))
        real(dp) :: c, M
        c = cos(q(1) - q(2))
        M = 2.0_dp - c**2
        dH(1) = (p(1) - p(2)*c) / M
        dH(2) = (2.0_dp*p(2) - p(1)*c) / M
    end function d_pH

    pure function d_qH(q, p) result(dH)
        real(dp), intent(in) :: q(:), p(:)
        real(dp) :: dH(size(q))
        real(dp) :: c, s, M, N, dT_dq1
        s = sin(q(1) - q(2))
        c = cos(q(1) - q(2))
        M = 2.0_dp - c**2
        N = p(1)**2 + 2.0_dp*p(2)**2 - 2.0_dp*p(1)*p(2)*c
        dT_dq1 = s * (p(1)*p(2)*M - N*c) / (M**2)
        dH(1) = dT_dq1 + 2.0_dp * sin(q(1))
        dH(2) = -dT_dq1 + sin(q(2))
    end function d_qH

end program test_dp_trajectory