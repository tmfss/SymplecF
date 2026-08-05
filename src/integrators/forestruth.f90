module symplecf_forestruth_mod
use symplecf_kinds_mod
use symplecf_system_mod
use abstract_integrator_mod
implicit none
    
    !===================================================================
    ! INTEGRADOR DE FOREST-RUTH (4ª Ordem)
    !===================================================================
    type, extends(integrator_t) :: forestruth4_t
    contains
        procedure :: init => init_fr4
        procedure :: step => step_fr4
        
        ! Passo interno base de 2ª ordem
        procedure, private :: verlet_step
    end type

contains

    !-------------------------------------------------------------------
    ! Inicialização do Integrador
    !-------------------------------------------------------------------
    subroutine init_fr4(this, target_sys, step_size)
        class(forestruth4_t), intent(inout) :: this
        class(system_t), target, intent(inout) :: target_sys
        real(dp), intent(in) :: step_size

        ! O Forest-Ruth não usa o espaço de fase estendido,
        ! então apenas acoplamos o sistema e o passo de tempo.
        call this%bind_system(target_sys, step_size)
    end subroutine

    !-------------------------------------------------------------------
    ! Passo Base Simétrico de 2ª Ordem (Position Verlet / Leapfrog)
    !-------------------------------------------------------------------
    subroutine verlet_step(this, dt_sub)
        class(forestruth4_t), intent(inout) :: this
        real(dp), intent(in) :: dt_sub
        
        ! 1. Avança os momentos (P) em meio sub-passo
        this%sys%p = this%sys%p - 0.5_dp * dt_sub * this%sys%get_dq(this%sys%q, this%sys%p)
        
        ! 2. Avança as posições (Q) em um sub-passo inteiro usando o P intermediário
        this%sys%q = this%sys%q + dt_sub * this%sys%get_dp(this%sys%q, this%sys%p)
        
        ! 3. Avança os momentos (P) no meio sub-passo restante
        this%sys%p = this%sys%p - 0.5_dp * dt_sub * this%sys%get_dq(this%sys%q, this%sys%p)
    end subroutine

    !-------------------------------------------------------------------
    ! Passo Principal de 4ª Ordem
    !-------------------------------------------------------------------
    subroutine step_fr4(this)
        class(forestruth4_t), intent(inout) :: this
        real(dp) :: gamma

        ! O fator gamma clássico de Forest-Ruth/Suzuki: 1 / (2 - 2^(1/3))
        gamma = 1.0_dp / (2.0_dp - 2.0_dp**(1.0_dp/3.0_dp))

        ! Aplica a composição fractal do Triple Jump (Idêntico à composição do Tao)
        call this%verlet_step(gamma * this%dt)
        call this%verlet_step((1.0_dp - 2.0_dp * gamma) * this%dt)
        call this%verlet_step(gamma * this%dt)
    end subroutine

end module symplecf_forestruth_mod