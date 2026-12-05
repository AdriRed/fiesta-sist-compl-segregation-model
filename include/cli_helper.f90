module cli_helper
   use iso_fortran_env, only: int8, int32, real64
   implicit none

   integer, parameter, private :: dp = real64
   integer, parameter, private :: ik = int32
   integer, parameter, private :: bk = int8

   type :: simulation_config
      real(dp) :: tau
      real(dp) :: field_force
      real(dp) :: hooke_constant
   end type simulation_config

contains

   function parse_arguments() result(conf)
      type(simulation_config) :: conf
      integer :: k, n_args
      character(len=256) :: arg
      character(len=:), allocatable :: trimmed_arg

      ! Procesar argumentos
      n_args = command_argument_count()
      k = 1
      do while (k <= n_args)
         call get_command_argument(k, arg)
         trimmed_arg = trim(arg)

         if (trimmed_arg == '--tau' .or. trimmed_arg == '-t') then
            call read_real_arg(k, n_args, 'tau', conf%tau)
         else if (trimmed_arg == '--hooke-constant' .or. trimmed_arg == '-k') then
            call read_real_arg(k, n_args, 'hooke-constant', conf%hooke_constant)
         else if (trimmed_arg == '--field-force' .or. trimmed_arg == '-f') then
            call read_real_arg(k, n_args, 'field-force', conf%field_force)
         end if
         ! else if (trimmed_arg == '--phi' .or. trimmed_arg == '-p') then
         !    call read_real_arg(k, n_args, 'phi', config%phi)
         ! end if
         k = k + 1
      end do
   end function parse_arguments
   subroutine read_real_arg(k, n_args, arg_name, value)
      integer, intent(inout) :: k
      integer, intent(in) :: n_args
      character(*), intent(in) :: arg_name
      real(dp), intent(out) :: value
      character(len=256) :: arg
      integer :: io

      k = k + 1
      if (k > n_args) call argument_error('Falta valor para '//arg_name)
      call get_command_argument(k, arg)
      read (arg, *, iostat=io) value
      if (io /= 0) call argument_error('Valor inválido para '//arg_name)
   end subroutine read_real_arg
   subroutine argument_error(message)
      character(*), intent(in) :: message
      write (*, *) 'Error: ', message
      stop 1
   end subroutine argument_error
   subroutine read_integer_arg(i, n_args, arg_name, value)
      integer, intent(inout) :: i
      integer, intent(in) :: n_args
      character(*), intent(in) :: arg_name
      integer, intent(out) :: value
      character(len=256) :: arg
      integer :: io

      i = i + 1
      if (i > n_args) call argument_error('Falta valor para ' // arg_name)
      call get_command_argument(i, arg)
      read(arg, *, iostat=io) value
      if (io /= 0) call argument_error('Valor inválido para ' // arg_name)
   end subroutine read_integer_arg

end module cli_helper
