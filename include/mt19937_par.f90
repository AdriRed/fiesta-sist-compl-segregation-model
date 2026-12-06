module mt19937_par
   implicit none
   private

   integer, parameter :: dp = selected_real_kind(12, 60)

   ! MT19937 parameters
   integer, parameter :: n = 624, m = 397
   integer, parameter :: n1 = n + 1
   integer, parameter :: mata  = -1727483681
   integer, parameter :: umask = -2147483647 - 1
   integer, parameter :: lmask =  2147483647
   integer, parameter :: tmaskb = -1658038656
   integer, parameter :: tmaskc = -272236544

   type, public :: mt19937_state
      private
      integer :: mt(0:n-1)
      integer :: mti = n1
   contains
      procedure :: sgrnd
      procedure :: init_genrand
      ! Las tres variantes, con nombres descriptivos del intervalo:
      procedure :: grnd_0_1_closed      ! [0, 1]   (Matsumoto genrand_real1)
      procedure :: grnd_0_1_half_open   ! [0, 1)   (Matsumoto genrand_real2)
      procedure :: grnd_0_1_open        ! (0, 1)   (Matsumoto genrand_real3)
   end type mt19937_state

contains

!=========================================================
   subroutine sgrnd(this, seed)
      class(mt19937_state), intent(inout) :: this
      integer, intent(in)                 :: seed
      integer :: i

      this%mt(0) = iand(seed, -1)
      do i = 1, n-1
         this%mt(i) = iand(69069 * this%mt(i-1), -1)
      end do
      this%mti = n
   end subroutine sgrnd

!=========================================================
   subroutine init_genrand(this, seed)
      class(mt19937_state), intent(inout) :: this
      integer, intent(in)                 :: seed
      integer :: i, latest

      this%mt(0) = seed
      latest = seed
      do i = 1, n-1
         latest = ieor(latest, ishft(latest, -30))
         latest = latest * 1812433253 + i
         this%mt(i) = latest
      end do
      this%mti = n
   end subroutine init_genrand

!=========================================================
   !> Avanza el estado MT19937 y devuelve el siguiente entero
   !> temperizado de 32 bits. El valor se interpreta como no-signado
   !> en [0, 2^32-1] aunque se almacene en un integer con signo
   !> (de ahí la corrección posterior con "if (y < 0)").
   function next_uint32(this) result(y)
      class(mt19937_state), intent(inout) :: this
      integer :: y, kk
      integer, parameter :: mag01(0:1) = (/ 0, mata /)

      if (this%mti >= n) then
         if (this%mti == n1) then
            call this%sgrnd(4357)
         end if

         do kk = 0, n-m-1
            y = ior(iand(this%mt(kk), umask), &
                    iand(this%mt(kk+1), lmask))
            this%mt(kk) = ieor(ieor(this%mt(kk+m), ishft(y,-1)), &
                               mag01(iand(y,1)))
         end do

         do kk = n-m, n-2
            y = ior(iand(this%mt(kk), umask), &
                    iand(this%mt(kk+1), lmask))
            this%mt(kk) = ieor(ieor(this%mt(kk+(m-n)), ishft(y,-1)), &
                               mag01(iand(y,1)))
         end do

         y = ior(iand(this%mt(n-1), umask), &
                 iand(this%mt(0), lmask))
         this%mt(n-1) = ieor(ieor(this%mt(m-1), ishft(y,-1)), &
                             mag01(iand(y,1)))

         this%mti = 0
      end if

      y = this%mt(this%mti)
      this%mti = this%mti + 1

      ! Tempering
      y = ieor(y, ishft(y, -11))
      y = ieor(y, iand(ishft(y, 7),  tmaskb))
      y = ieor(y, iand(ishft(y, 15), tmaskc))
      y = ieor(y, ishft(y, -18))
   end function next_uint32

!=========================================================
   !> Real pseudoaleatorio uniforme en [0, 1]  (AMBOS extremos incluidos).
   !> Equivale a genrand_real1() de Matsumoto.
   !> Contiene 2^32 valores equiprobables.
   function grnd_0_1_closed(this) result(r)
      class(mt19937_state), intent(inout) :: this
      real(dp) :: r
      integer  :: y

      y = next_uint32(this)

      if (y < 0) then
         r = (dble(y) + 2.0d0**32) / (2.0d0**32 - 1.0d0)
      else
         r = dble(y) / (2.0d0**32 - 1.0d0)
      end if
   end function grnd_0_1_closed

!=========================================================
   !> Real pseudoaleatorio uniforme en [0, 1)  (0 incluido, 1 excluido).
   !> Equivale a genrand_real2() de Matsumoto.
   !> Máximo alcanzable: 1 - 2^-32.
   function grnd_0_1_half_open(this) result(r)
      class(mt19937_state), intent(inout) :: this
      real(dp) :: r
      integer  :: y

      y = next_uint32(this)

      if (y < 0) then
         r = (dble(y) + 2.0d0**32) / 2.0d0**32
      else
         r = dble(y) / 2.0d0**32
      end if
   end function grnd_0_1_half_open

!=========================================================
   !> Real pseudoaleatorio uniforme en (0, 1)  (AMBOS extremos excluidos).
   !> Equivale a genrand_real3() de Matsumoto.
   !> Mínimo 2^-33, máximo 1 - 2^-33. El desplazamiento +0.5 evita
   !> que el resultado sea exactamente 0.0 o 1.0 → seguro para
   !> log(), 1/x, etc. (no puede producir NaN por esta vía).
   function grnd_0_1_open(this) result(r)
      class(mt19937_state), intent(inout) :: this
      real(dp) :: r
      integer  :: y

      y = next_uint32(this)

      if (y < 0) then
         r = (dble(y) + 2.0d0**32 + 0.5d0) / 2.0d0**32
      else
         r = (dble(y) + 0.5d0) / 2.0d0**32
      end if
   end function grnd_0_1_open

end module mt19937_par