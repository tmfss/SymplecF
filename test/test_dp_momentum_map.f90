program test_dp_momentum_map
    use symplecf_kinds_mod, only: dp
    use symplecf_mod, only: system_t, tao4_t
    implicit none

    real(dp), parameter :: PI = 3.14159265358979323846_dp
    integer,  parameter :: N_GRID = 60
    real(dp), parameter :: DT = 0.05_dp
    real(dp), parameter :: MAX_TIME = 100.0_dp
    real(dp), parameter :: OMEGA_TAO = 20.0_dp
    real(dp), parameter :: D0 = 1.0e-8_dp
    integer,  parameter :: N_RENORM = 10

    type(system_t), target :: sys, sys_pert
    type(tao4_t)           :: integ, integ_pert

    integer  :: i, j, step, max_steps, map_unit
    real(dp) :: p1_0, p2_0, dp_grid, time2flip, current_time
    real(dp) :: dist_d, lyap_sum, MLE
    real(dp), allocatable :: q_diff(:), p_diff(:)

    max_steps = int(MAX_TIME / DT)
    dp_grid = (2.0_dp * PI) / real(N_GRID - 1, dp)
    allocate(q_diff(2), p_diff(2))

    open(newunit=map_unit, file='data/test_dp_momentum_map.dat', status='replace')
    write(map_unit, '(A)') '# p1_0          p2_0          t_flip        MLE_Lyapunov'

    print *, "Running momentum-space scan (", N_GRID, "x", N_GRID, ")..."

    do i = 1, N_GRID
        p1_0 = -PI + real(i - 1, dp) * dp_grid

        do j = 1, N_GRID
            p2_0 = -PI + real(j - 1, dp) * dp_grid

            call sys%new([0.0_dp, 0.0_dp], [p1_0, p2_0], d_qH, d_pH)
            call integ%init(sys, DT, OMEGA_TAO)

            call sys_pert%new([D0, 0.0_dp], [p1_0, p2_0], d_qH, d_pH)
            call integ_pert%init(sys_pert, DT, OMEGA_TAO)

            time2flip = 0.0_dp
            lyap_sum  = 0.0_dp
            current_time = 0.0_dp

            do step = 1, max_steps
                call integ%step()
                call integ_pert%step()
                current_time = current_time + DT

                if (time2flip == 0.0_dp) then
                    if (abs(sys%q(1)) >= PI .or. abs(sys%q(2)) >= PI) then
                        time2flip = current_time
                    end if
                end if

                if (mod(step, N_RENORM) == 0) then
                    q_diff = sys_pert%q - sys%q
                    p_diff = sys_pert%p - sys%p
                    dist_d = sqrt(sum(q_diff**2) + sum(p_diff**2))

                    if (dist_d > 0.0_dp) then
                        lyap_sum = lyap_sum + log(dist_d / D0)
                        sys_pert%q = sys%q + q_diff * (D0 / dist_d)
                        sys_pert%p = sys%p + p_diff * (D0 / dist_d)
                        call integ_pert%init(sys_pert, DT, OMEGA_TAO)
                    end if
                end if
            end do

            MLE = lyap_sum / current_time
            write(map_unit, '(4F18.8)') p1_0, p2_0, time2flip, MLE

            call sys%kill()
            call sys_pert%kill()
        end do

        write(map_unit, *)
    end do

    close(map_unit)
    print *, "Done. Saved 'test_dp_momentum_map.dat'."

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

end program test_dp_momentum_map