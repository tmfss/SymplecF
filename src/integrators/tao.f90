module symplecf_tao_mod
use symplecf_kinds_mod
use symplecf_system_mod
use abstract_integrator_mod
implicit none

    !> Irrational constant for fourth-order time step
    real(dp), parameter, private :: gamma_cons = 1.0_dp / (2.0_dp - 2.0_dp**(1.0_dp/3.0_dp))
    
    type, extends(integrator_t) :: tao4_t
        !> Phantom positions and momenta
        real(dp), allocatable :: X(:), Y(:)
        !> Coupling constant
        real(dp) :: omega
        !> Workflow variables
        real(dp) :: c, s
        real(dp), allocatable :: v1(:), v2(:), old_Q(:), old_P(:)
    contains
        procedure :: init => init_tao4
        procedure :: step => step_tao4_phi4
        procedure, private :: step_A
        procedure, private :: step_B
        procedure, private :: step_C
        procedure, private :: tao_phi2
    end type

    interface tao4
        module procedure init_tao4
    end interface

contains

    subroutine init_tao4(this, target_sys, step_size, coupling_omega)
        class(tao4_t), intent(inout) :: this
        class(system_t), target, intent(inout) :: target_sys
        real(dp), intent(in) :: step_size
        real(dp), intent(in) :: coupling_omega
        !> Molei Tao's integrator need the target_system, the time step and the coupling constant
        this%omega = coupling_omega
        call this%bind_system(target_sys, step_size)
        !> We start the phantom system too
        init_phatom: block
            integer(i4) :: dim
            dim = target_sys%degrees_of_freedom
            if (allocated(this%X)) deallocate(this%X, this%Y, this%v1, this%v2, this%old_Q, this%old_P)
            allocate(this%X(dim), this%Y(dim))
            allocate(this%v1(dim), this%v2(dim), this%old_Q(dim), this%old_P(dim))
            this%X = target_sys%q
            this%Y = target_sys%p
        end block init_phatom
    end subroutine

    subroutine step_A(this, dt_sub)
        class(tao4_t), intent(inout) :: this
        real(dp), intent(in) :: dt_sub
        !> Step A:
        ! step in real momentum
        this%sys%p = this%sys%p - dt_sub * this%sys%get_dq(this%sys%q, this%Y)
        ! step in phantom position
        this%X = this%X + dt_sub * this%sys%get_dp(this%sys%q, this%Y)
    end subroutine

    subroutine step_B(this, dt_sub)
        class(tao4_t), intent(inout) :: this
        real(dp), intent(in) :: dt_sub
        !> Step B:
        ! step in real position
        this%sys%q = this%sys%q + dt_sub * this%sys%get_dp(this%X, this%sys%p)
        ! step in phantom momentum
        this%Y = this%Y - dt_sub * this%sys%get_dq(this%X, this%sys%p)
    end subroutine

    subroutine step_C(this, dt_sub)
        class(tao4_t), intent(inout) :: this
        real(dp), intent(in) :: dt_sub
        
        this%c = cos(2.0_dp * this%omega * dt_sub)
        this%s = sin(2.0_dp * this%omega * dt_sub)

        this%old_Q = this%sys%q
        this%old_P = this%sys%p

        this%v1 =  this%c * (this%old_Q - this%X) + this%s * (this%old_P - this%Y)
        this%v2 = -this%s * (this%old_Q - this%X) + this%c * (this%old_P - this%Y)

        this%sys%q = 0.5_dp * (this%old_Q + this%X + this%v1)
        this%sys%p = 0.5_dp * (this%old_P + this%Y + this%v2)
        this%X     = 0.5_dp * (this%old_Q + this%X - this%v1)
        this%Y     = 0.5_dp * (this%old_P + this%Y - this%v2)
    end subroutine

    subroutine tao_phi2(this, dt_sub)
        class(tao4_t), intent(inout) :: this
        real(dp), intent(in) :: dt_sub
        !> 1a. Half-step A
        call this%step_A(dt_sub / 2.0_dp)
        !> 1b. Half-step B
        call this%step_B(dt_sub / 2.0_dp)
        !> 2. Whole-step C
        call this%step_C(dt_sub)
        !> 3a. Half-step B
        call this%step_B(dt_sub / 2.0_dp)
        !> 3b. Half-step A
        call this%step_A(dt_sub / 2.0_dp)
    end subroutine

    subroutine step_tao4_phi4(this)
        class(tao4_t), intent(inout) :: this
        !> 1. Forward in time
        call this%tao_phi2(gamma_cons * this%dt)
        !> 2. Backward in time
        call this%tao_phi2((1.0_dp - 2.0_dp * gamma_cons) * this%dt)
        !> 3. Forward in time
        call this%tao_phi2(gamma_cons * this%dt)
    end subroutine

end module symplecf_tao_mod