module symplecf_tao_mod
use symplecf_kinds_mod
use symplecf_system_mod
use abstract_integrator_mod
implicit none
    
!===================================================================
    ! 2. O INTEGRADOR DE TAO (4ª Ordem)
    !===================================================================
    type, extends(integrator_t) :: tao4_t
        real(dp), allocatable :: X(:), Y(:)
        real(dp) :: omega
    contains
        procedure :: init => init_tao4
        procedure :: step => step_tao4_phi4
        ! Passos internos do Tao (escondidos do usuário final)
        procedure, private :: step_A
        procedure, private :: step_B
        procedure, private :: step_C
        procedure, private :: tao_phi2
    end type

contains

    !-------------------------------------------------------------------
    ! Implementação do Integrador de TAO
    !-------------------------------------------------------------------
    subroutine init_tao4(this, target_sys, step_size, coupling_omega)
        class(tao4_t), intent(inout) :: this
        class(system_t), target, intent(inout) :: target_sys
        real(dp), intent(in) :: step_size
        real(dp), intent(in) :: coupling_omega
        integer(i4) :: dim

        call this%bind_system(target_sys, step_size)
        this%omega = coupling_omega
        
        ! Aloca o espaço de fase estendido (X, Y) do método de Tao
        dim = target_sys%degrees_of_freedom
        if (allocated(this%X)) deallocate(this%X, this%Y)
        allocate(this%X(dim), this%Y(dim))
        
        ! Inicializa X e Y com os mesmos valores de Q e P iniciais
        this%X = target_sys%q
        this%Y = target_sys%p
    end subroutine

    subroutine step_A(this, dt_sub)
        class(tao4_t), intent(inout) :: this
        real(dp), intent(in) :: dt_sub
        
        ! Q = Q , P = P - dt * dH/dQ(Q, Y)
        this%sys%p = this%sys%p - dt_sub * this%sys%get_dq(this%sys%q, this%Y)
        ! X = X + dt * dH/dP(Q, Y) , Y = Y
        this%X = this%X + dt_sub * this%sys%get_dp(this%sys%q, this%Y)
    end subroutine

    subroutine step_B(this, dt_sub)
        class(tao4_t), intent(inout) :: this
        real(dp), intent(in) :: dt_sub
        
        ! Q = Q + dt * dH/dP(X, P)
        this%sys%q = this%sys%q + dt_sub * this%sys%get_dp(this%X, this%sys%p)
        ! Y = Y - dt * dH/dQ(X, P)
        this%Y = this%Y - dt_sub * this%sys%get_dq(this%X, this%sys%p)
    end subroutine

    subroutine step_C(this, dt_sub)
        class(tao4_t), intent(inout) :: this
        real(dp), intent(in) :: dt_sub
        real(dp) :: c, s
        real(dp), allocatable :: v1(:), v2(:), old_Q(:), old_P(:)
        integer(i4) :: dim

        dim = this%sys%degrees_of_freedom
        allocate(v1(dim), v2(dim), old_Q(dim), old_P(dim))

        c = cos(2.0_dp * this%omega * dt_sub)
        s = sin(2.0_dp * this%omega * dt_sub)

        old_Q = this%sys%q
        old_P = this%sys%p

        ! Mistura dos osciladores
        v1 =  c * (old_Q - this%X) + s * (old_P - this%Y)
        v2 = -s * (old_Q - this%X) + c * (old_P - this%Y)

        this%sys%q = 0.5_dp * (old_Q + this%X + v1)
        this%sys%p = 0.5_dp * (old_P + this%Y + v2)
        this%X     = 0.5_dp * (old_Q + this%X - v1)
        this%Y     = 0.5_dp * (old_P + this%Y - v2)
    end subroutine

    subroutine tao_phi2(this, dt_sub)
        class(tao4_t), intent(inout) :: this
        real(dp), intent(in) :: dt_sub

        call this%step_A(dt_sub / 2.0_dp)
        call this%step_B(dt_sub / 2.0_dp)
        call this%step_C(dt_sub)
        call this%step_B(dt_sub / 2.0_dp)
        call this%step_A(dt_sub / 2.0_dp)
    end subroutine

    subroutine step_tao4_phi4(this)
        class(tao4_t), intent(inout) :: this
        real(dp) :: gamma

        ! gamma = 1 / (2 - 2^(1/3))
        gamma = 1.0_dp / (2.0_dp - 2.0_dp**(1.0_dp/3.0_dp))

        ! Aplica a composição fractal do Triple Jump
        call this%tao_phi2(gamma * this%dt)
        call this%tao_phi2((1.0_dp - 2.0_dp * gamma) * this%dt)
        call this%tao_phi2(gamma * this%dt)
    end subroutine

end module symplecf_tao_mod