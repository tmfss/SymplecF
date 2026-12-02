program pendulum_flip_map_tao
    use symplecf_kinds_mod
    use symplecf_system_mod
    use symplecf_tao_mod
    implicit none

    real(dp), parameter :: PI = 3.14159265358979323846_dp
    integer,  parameter :: N_GRID = 100
    real(dp), parameter :: DT = 0.05_dp
    real(dp), parameter :: MAX_TIME = 50.0_dp
    real(dp), parameter :: E_SEPARATRIX = 1.0_dp
    real(dp), parameter :: OMEGA_TAO = 10.0_dp

    type(system_t), target :: sys
    type(tao4_t)           :: integrator

    integer  :: i, j, step, max_steps, file_unit
    real(dp) :: theta_0, p_0, current_time, time2flip, E
    real(dp) :: dtheta, dp_grid

    dtheta    = (2.0_dp * PI) / real(N_GRID - 1, dp)
    dp_grid   = (2.0_dp * PI) / real(N_GRID - 1, dp)
    max_steps = int(MAX_TIME / DT)

    open(newunit=file_unit, file='data/pendulum_flip_map_tao.dat', status='replace')
    write(file_unit, '(A)') '# theta_0        p_0              time2flip'

    print *, "Starting phase space scan (Tao4)..."

    do i = 1, N_GRID
        theta_0 = -PI + real(i - 1, dp) * dtheta

        do j = 1, N_GRID
            p_0 = -PI + real(j - 1, dp) * dp_grid

            E = 0.5_dp * p_0**2 - cos(theta_0)

            if (E < E_SEPARATRIX) then
                time2flip = 0.0_dp
            else
                call sys%new([theta_0], [p_0], pend_dh_dq, pend_dh_dp)
                call integrator%init(sys, DT, OMEGA_TAO)

                time2flip    = 0.0_dp
                current_time = 0.0_dp

                do step = 1, max_steps
                    call integrator%step()
                    current_time = current_time + DT

                    if (abs(sys%q(1) - theta_0) >= PI) then
                        time2flip = current_time
                        exit
                    end if
                end do

                call sys%kill()
            end if

            write(file_unit, '(3F18.8)') theta_0, p_0, time2flip
        end do

        write(file_unit, *)
    end do

    close(file_unit)
    print *, "Done. Output written to 'pendulum_flip_map_tao.dat'."

contains

    pure function pend_dh_dq(q, p) result(dh_dq)
        real(dp), intent(in) :: q(:), p(:)
        real(dp) :: dh_dq(size(q))
        dh_dq = sin(q)
    end function pend_dh_dq

    pure function pend_dh_dp(q, p) result(dh_dp)
        real(dp), intent(in) :: q(:), p(:)
        real(dp) :: dh_dp(size(q))
        dh_dp = p
    end function pend_dh_dp

end program pendulum_flip_map_tao