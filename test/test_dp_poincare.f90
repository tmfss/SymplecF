program test_dp_poincare
    use symplecf_kinds_mod, only: dp
    use symplecf_mod, only: system_t, tao4_t
    implicit none

    real(dp), parameter :: DT = 0.05_dp
    real(dp), parameter :: MAX_TIME = 1500.0_dp
    real(dp), parameter :: OMEGA_TAO = 10.0_dp
    integer,  parameter :: N_TRAJ = 12
    real(dp), parameter :: E_levels(*) = [-2.5_dp, -2.0_dp, -1.75_dp, -1.5_dp]

    type(system_t), target :: sys
    type(tao4_t)           :: integ

    integer  :: i, traj, step, max_steps, file_unit
    real(dp) :: E, p2_max, p1_init, p2_init
    real(dp), allocatable :: old_q(:), old_p(:), q_cross(:), p_cross(:)
    character(len=40) :: filename

    max_steps = int(MAX_TIME / DT)
    allocate(old_q(2), old_p(2), q_cross(2), p_cross(2))

    print *, "Running Poincare sections test..."

    do i = 1, size(E_levels)
        E = E_levels(i)
        p2_max = sqrt(2.0_dp * (E + 3.0_dp))

        write(filename, '("data/test_dp_poincare_E",I0,".dat")') i
        open(newunit=file_unit, file=filename, status='replace')
        write(file_unit, '("# Energy: ", F8.3)') E
        write(file_unit, '("# Traj_ID     q2_cross            p2_cross")')

        do traj = 1, N_TRAJ
            p2_init = -p2_max + real(traj - 1, dp) * (2.0_dp * p2_max) / real(N_TRAJ - 1, dp)
            p1_init = p2_init + sqrt(max(0.0_dp, 2.0_dp * (E + 3.0_dp) - p2_init**2))

            call sys%new([0.0_dp, 0.0_dp], [p1_init, p2_init], d_qH, d_pH)
            call integ%init(sys, DT, OMEGA_TAO)

            do step = 1, max_steps
                old_q = sys%q
                old_p = sys%p
                call integ%step()

                if (old_q(1) < 0.0_dp .and. sys%q(1) >= 0.0_dp) then
                    call sys%poincare_crossing(old_q, old_p, 1, 0.0_dp, q_cross, p_cross)
                    write(file_unit, '(I4, 2F20.8)') traj, q_cross(2), p_cross(2)
                end if
            end do

            call sys%kill()
        end do

        close(file_unit)
    end do

    print *, "Done. Saved 'test_dp_poincare_E1..E4.dat'."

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

end program test_dp_poincare