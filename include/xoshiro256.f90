module xoshiro256
   use iso_fortran_env, only: int64, real64
   implicit none
   private
   public :: rng_t

   type :: rng_t
      integer(int64) :: s(4)
   contains
      procedure :: seed, next, uniform, jump
   end type rng_t

contains

   ! Expande una semilla entera a los 256 bits de estado con SplitMix64
   subroutine seed(this, seed_value)
      class(rng_t), intent(inout) :: this
      integer(int64), intent(in) :: seed_value
      integer(int64) :: x, z
      integer :: i
      x = seed_value
      do i = 1, 4
         x = x + int(z'9E3779B97F4A7C15', int64)
         z = x
         z = ieor(z, ishft(z, -30))*int(z'BF58476D1CE4E5B9', int64)
         z = ieor(z, ishft(z, -27))*int(z'94D049BB133111EB', int64)
         this%s(i) = ieor(z, ishft(z, -31))
      end do
   end subroutine seed

   integer(int64) function next(this) result(r)
      class(rng_t), intent(inout) :: this
      integer(int64) :: t
      r = ishftc(this%s(2)*5_int64, 7)*9_int64
      t = ishft(this%s(2), 17)
      this%s(3) = ieor(this%s(3), this%s(1))
      this%s(4) = ieor(this%s(4), this%s(2))
      this%s(2) = ieor(this%s(2), this%s(3))
      this%s(1) = ieor(this%s(1), this%s(4))
      this%s(3) = ieor(this%s(3), t)
      this%s(4) = ishftc(this%s(4), 45)
   end function next

   ! Real uniforme en [0, 1)
   real(real64) function uniform(this) result(u)
      class(rng_t), intent(inout) :: this
      u = real(ishft(this%next(), -11), real64)*2.0_real64**(-53)
   end function uniform

   ! Avanza 2**128 pasos
   subroutine jump(this)
      class(rng_t), intent(inout) :: this
      integer(int64) :: jmp(4), acc(4), dummy
      integer :: i, b
      jmp = [int(z'180EC6D33CFD0ABA', int64), int(z'D5A61266F0C9392C', int64), &
             int(z'A9582618E03FC9AA', int64), int(z'39ABDC4529B1661C', int64)]
      acc = 0_int64
      do i = 1, 4
         do b = 0, 63
            if (btest(jmp(i), b)) acc = ieor(acc, this%s)
            dummy = this%next()
         end do
      end do
      this%s = acc
   end subroutine jump

end module xoshiro256