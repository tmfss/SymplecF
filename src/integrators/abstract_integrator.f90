module abstract_integrator_mod
use symplecf_kinds_mod
use symplecf_system_mod
implicit none

    type, abstract :: integrator_t
        class(system_t), pointer :: sys => null()
        real(dp) :: dt
    contains
        procedure :: bind_system => bind_sys_to_integrator
        procedure(step_interface), deferred :: step
    end type

    abstract interface
        subroutine step_interface(this)
            import :: integrator_t
            class(integrator_t), intent(inout) :: this
        end subroutine step_interface
    end interface

contains

    subroutine bind_sys_to_integrator(this, target_sys, step_size)
        class(integrator_t), intent(inout) :: this
        class(system_t), target, intent(inout) :: target_sys
        real(dp), intent(in) :: step_size

        this%sys => target_sys
        this%dt = step_size
    end subroutine

end module abstract_integrator_mod