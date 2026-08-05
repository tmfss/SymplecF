module symplecf
  implicit none
  private

  public :: say_hello
contains
  subroutine say_hello
    print *, "Hello, symplecf!"
  end subroutine say_hello
end module symplecf
