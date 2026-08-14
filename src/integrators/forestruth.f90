module symplecf_forestruth_mod
use symplecf_kinds_mod
use symplecf_system_mod
use abstract_integrator_mod
implicit none

    !> Irrational constant for fourth-order time step
    real(dp), parameter, private :: gamma_cons = 1.0_dp / (2.0_dp - 2.0_dp**(1.0_dp/3.0_dp))
    
    type, extends(integrator_t) :: fr4_t
    contains
        procedure :: init => init_fr4
        procedure :: step => step_fr4
        procedure, private :: verlet_step
    end type

contains

    subroutine init_fr4(this, target_sys, step_size)
        class(fr4_t), intent(inout) :: this
        class(system_t), target, intent(inout) :: target_sys
        real(dp), intent(in) :: step_size
        !> Forest-Ruth integrator just need the target_system and the time step
        call this%bind_system(target_sys, step_size)
    end subroutine

    subroutine verlet_step(this, dt_sub)
        class(fr4_t), intent(inout) :: this
        real(dp), intent(in) :: dt_sub
        !> 1. Advance p values in half-step
        this%sys%p = this%sys%p - 0.5_dp * dt_sub * this%sys%get_dq(this%sys%q, this%sys%p)
        !> 2. Advance q values in whole-step
        this%sys%q = this%sys%q + dt_sub * this%sys%get_dp(this%sys%q, this%sys%p)
        !> 3. Advance p values in another half-step
        this%sys%p = this%sys%p - 0.5_dp * dt_sub * this%sys%get_dq(this%sys%q, this%sys%p)
    end subroutine

    subroutine step_fr4(this)
        class(fr4_t), intent(inout) :: this
        !> 1. Forward in time
        call this%verlet_step(gamma_cons * this%dt)
        !> 2. Backward in time
        call this%verlet_step((1.0_dp - 2.0_dp * gamma_cons) * this%dt)
        !> 3. Forward in time
        call this%verlet_step(gamma_cons * this%dt)
    end subroutine

end module symplecf_forestruth_mod