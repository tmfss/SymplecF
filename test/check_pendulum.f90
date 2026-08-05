program pendulum_flip_map
    use symplecf_kinds_mod
    use symplecf_system_mod
    use symplecf_forestruth_mod
    implicit none

    !===================================================================
    ! PARÂMETROS DA SIMULAÇÃO
    !===================================================================
    real(dp), parameter :: PI = 3.14159265358979323846_dp
    integer,  parameter :: N_GRID = 5000           ! Resolução da grade (NxN)
    real(dp), parameter :: DT = 0.05_dp           ! Passo de tempo
    real(dp), parameter :: MAX_TIME = 500.0_dp     ! Tempo limite de simulação
    real(dp), parameter :: E_SEPARATRIX = 1.0_dp  ! Energia necessária para flipar

    ! Variáveis do sistema e integrador
    type(system_t), target :: sys
    type(forestruth4_t)    :: integrator
    
    ! Variáveis de controle
    integer :: i, j, step, max_steps
    real(dp) :: theta_0, p_0, current_time, time2flip, E
    real(dp) :: dtheta, dp_grid
    integer  :: file_unit

    !===================================================================
    ! INICIALIZAÇÃO
    !===================================================================
    ! Define os incrementos da grade de -PI a PI
    dtheta  = (2.0_dp * PI) / real(N_GRID - 1, dp)
    dp_grid = (2.0_dp * PI) / real(N_GRID - 1, dp)
    max_steps = int(MAX_TIME / DT)

    ! Abre o arquivo de saída
    open(newunit=file_unit, file='pendulum_flip_map.dat', status='replace')
    write(file_unit, '(A)') '# theta_0        p_0              time2flip'

    print *, "Iniciando varredura no espaço de fase..."

    !===================================================================
    ! LOOP NO ESPAÇO DE FASE
    !===================================================================
    do i = 1, N_GRID
        theta_0 = -PI + real(i - 1, dp) * dtheta
        
        do j = 1, N_GRID
            p_0 = -PI + real(j - 1, dp) * dp_grid

            ! 1. Verifica a energia antes de rodar
            E = 0.5_dp * p_0**2 - cos(theta_0)

            if (E <= E_SEPARATRIX) then
                ! Não tem energia para flipar (está na região de libração)
                time2flip = 0.0_dp
            else
                ! Tem energia (está na região de rotação), roda a simulação
                call sys%new([theta_0], [p_0], pend_dh_dq, pend_dh_dp)
                call integrator%init(sys, DT)

                time2flip = 0.0_dp
                current_time = 0.0_dp

                do step = 1, max_steps
                    call integrator%step()
                    current_time = current_time + DT

                    ! 2. Checa se o pêndulo flipou (varreu um ângulo de PI a partir do início)
                    if (abs(sys%q(1) - theta_0) >= PI) then
                        time2flip = current_time
                        exit
                    end if
                end do

                ! Destrói o sistema para desalocar a memória antes do próximo ponto
                call sys%kill()
            end if

            ! Escreve os dados (theta, p_theta, tempo)
            write(file_unit, '(3F18.8)') theta_0, p_0, time2flip
        end do
        
        ! Linha em branco essencial para plotagem de superfícies/mapas no Gnuplot
        write(file_unit, *) 
    end do

    close(file_unit)
    print *, "Simulação concluída! Arquivo 'pendulum_flip_map.dat' gerado com sucesso."

contains

!===================================================================
    ! DERIVADAS DO HAMILTONIANO DO PÊNDULO
    !===================================================================
    pure function pend_dh_dq(q, p) result(dh_dq)
        real(dp), intent(in) :: q(:), p(:)
        real(dp) :: dh_dq(size(q))
        
        ! dH/dq = sin(q)
        dh_dq = sin(q)
    end function pend_dh_dq

    pure function pend_dh_dp(q, p) result(dh_dp)
        real(dp), intent(in) :: q(:), p(:)
        real(dp) :: dh_dp(size(q))
        
        ! dH/dp = p
        dh_dp = p
    end function pend_dh_dp

end program pendulum_flip_map