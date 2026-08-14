module symplecf_system_mod
use symplecf_kinds_mod
implicit none

    abstract interface
        pure function generic_force(q,p) result( dot_something )
            import :: dp
            real(dp), intent(in) :: q(:) , p(:)
            real(dp) :: dot_something(size(q))
        end function generic_force
    end interface


    !> Interface for a given system
    type :: system_t
        integer(i4) :: degrees_of_freedom
        real(dp), allocatable :: q(:) , q_0(:)
        real(dp), allocatable :: p(:) , p_0(:)

        procedure(generic_force), private, pointer, nopass :: dot_q => null()
        procedure(generic_force), private, pointer, nopass :: dot_p => null()

    contains
        !> Deferred procedures for binding the forces in symplect notation


        procedure, private :: allocate_system_variables
        procedure, private :: bind_q_force
        procedure, private :: bind_p_force
        procedure, private :: get_dq_current_state
        procedure, private :: get_dq_at_state
        procedure, private :: get_dp_current_state
        procedure, private :: get_dp_at_state

        procedure :: new => create_system
        procedure :: kill => destroy_system

        generic :: get_dq => get_dq_current_state , get_dq_at_state
        generic :: get_dp => get_dp_current_state , get_dp_at_state

        procedure, private :: eval_henon
        procedure :: poincare_crossing => get_poincare_crossing
        
    end type

contains

subroutine allocate_system_variables( this , init_q , init_p )
    class(system_t), intent(inout) :: this
    real(dp), intent(in) :: init_q(:) , init_p(:)
    integer(i4) :: dim

    dim = size(init_p)
    
    this%degrees_of_freedom = dim

    if (allocated( this%q )) deallocate( this%q , this%p , this%q_0 , this%p_0 )
    allocate( this%q(1:dim) , this%p(1:dim) , this%q_0(1:dim) , this%p_0(1:dim) )

    this%q_0 = init_q
    this%p_0 = init_p
    this%q   = init_q
    this%p   = init_p
end subroutine allocate_system_variables

subroutine create_system( this , init_q , init_p , drift_q , drift_p )
    class(system_t), intent(inout) :: this
    real(dp), intent(in) :: init_q(:) , init_p(:)
    procedure(generic_force)    :: drift_q
    procedure(generic_force)    :: drift_p

    if (size(init_p)/=size(init_q)) error stop "Arrays dimensions don't match"
    
    call this%allocate_system_variables( init_q , init_p )

    call this%bind_q_force( drift_q )
    call this%bind_p_force( drift_p )

end subroutine create_system

subroutine destroy_system( this )
    class(system_t), intent(inout) :: this

    if (allocated( this%q )) deallocate( this%q , this%p , this%q_0 , this%p_0 )
    this%degrees_of_freedom = 0

    this%dot_q => null()
    this%dot_p => null()

end subroutine destroy_system

subroutine bind_q_force(this, func)
    class(system_t), intent(inout) :: this
    procedure(generic_force)    :: func
    this%dot_q => func
end subroutine

subroutine bind_p_force(this, func)
    class(system_t), intent(inout) :: this
    procedure(generic_force)    :: func
    this%dot_p => func
end subroutine


pure function get_dq_current_state( this ) result( dot_something )
    class(system_t), intent(in) :: this
    real(dp) :: dot_something(1:this%degrees_of_freedom)
    dot_something = this%get_dq_at_state( this%q, this%p )
end function get_dq_current_state
    
pure function get_dq_at_state( this , state_q , state_p ) result( dot_something )
    class(system_t), intent(in) :: this
    real(dp), intent(in) :: state_q(:) , state_p(:)
    real(dp) :: dot_something(1:this%degrees_of_freedom)
    
    if (associated(this%dot_q)) then
        dot_something = this%dot_q( state_q, state_p )
    else
        error stop "Pointers aren't associated"
    endif
end function 

pure function get_dp_current_state( this ) result( dot_something )
    class(system_t), intent(in) :: this
    real(dp) :: dot_something(1:this%degrees_of_freedom)
    dot_something = this%get_dp_at_state( this%q, this%p )
end function get_dp_current_state
    
pure function get_dp_at_state( this , state_q , state_p ) result( dot_something )
    class(system_t), intent(in) :: this
    real(dp), intent(in) :: state_q(:) , state_p(:)
    real(dp) :: dot_something(1:this%degrees_of_freedom)
    
    if (associated(this%dot_p)) then
        dot_something = this%dot_p( state_q, state_p )
    else
        error stop "Pointers aren't associated"
    endif
end function 


    !> Encontra o cruzamento exato com a seção de Poincaré usando RK4 espacial
    subroutine get_poincare_crossing(this, q_old, p_old, sec_idx, sec_val, q_cross, p_cross)
        class(system_t), intent(in) :: this
        real(dp), intent(in)  :: q_old(:), p_old(:)
        integer(i4), intent(in) :: sec_idx
        real(dp), intent(in)  :: sec_val
        real(dp), intent(out) :: q_cross(:), p_cross(:)

        real(dp) :: h
        real(dp), allocatable :: kq1(:), kp1(:), kq2(:), kp2(:)
        real(dp), allocatable :: kq3(:), kp3(:), kq4(:), kp4(:)
        real(dp), allocatable :: q_tmp(:), p_tmp(:)
        integer(i4) :: dim

        dim = this%degrees_of_freedom
        allocate(kq1(dim), kp1(dim), kq2(dim), kp2(dim))
        allocate(kq3(dim), kp3(dim), kq4(dim), kp4(dim))
        allocate(q_tmp(dim), p_tmp(dim))

        
        h = sec_val - q_old(sec_idx)

        call this%eval_henon(q_old, p_old, sec_idx, kq1, kp1)
        q_tmp = q_old + 0.5_dp * h * kq1
        p_tmp = p_old + 0.5_dp * h * kp1
        call this%eval_henon(q_tmp, p_tmp, sec_idx, kq2, kp2)
        q_tmp = q_old + 0.5_dp * h * kq2
        p_tmp = p_old + 0.5_dp * h * kp2
        call this%eval_henon(q_tmp, p_tmp, sec_idx, kq3, kp3)
        q_tmp = q_old + h * kq3
        p_tmp = p_old + h * kp3
        call this%eval_henon(q_tmp, p_tmp, sec_idx, kq4, kp4)

        q_cross = q_old + (h / 6.0_dp) * (kq1 + 2.0_dp*kq2 + 2.0_dp*kq3 + kq4)
        p_cross = p_old + (h / 6.0_dp) * (kp1 + 2.0_dp*kp2 + 2.0_dp*kp3 + kp4)

        q_cross(sec_idx) = sec_val
    end subroutine get_poincare_crossing

    !> Rotina auxiliar que converte as derivadas temporais em espaciais
    subroutine eval_henon(this, q, p, sec_idx, dq_out, dp_out)
        class(system_t), intent(in) :: this
        real(dp), intent(in)  :: q(:), p(:)
        integer(i4), intent(in) :: sec_idx
        real(dp), intent(out) :: dq_out(:), dp_out(:)
        
        real(dp), allocatable :: vel_q(:), vel_p(:)
        real(dp) :: q_dot_k
        integer(i4) :: dim
        dim = this%degrees_of_freedom
        allocate(vel_q(dim), vel_p(dim))
        vel_q = this%get_dp(q, p)
        vel_p = -this%get_dq(q, p) 
        q_dot_k = vel_q(sec_idx)
        dq_out = vel_q / q_dot_k
        dp_out = vel_p / q_dot_k
    end subroutine eval_henon

end module symplecf_system_mod