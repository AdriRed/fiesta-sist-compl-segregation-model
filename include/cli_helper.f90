module cli_helper
   use iso_fortran_env, only: int8, int32, real64
   implicit none

   integer, parameter, private :: dp = real64
   integer, parameter, private :: ik = int32
   integer, parameter, private :: bk = int8

   type :: simulation_config
      real(dp) :: rho_0, alpha, m, temperature
      integer(ik) :: time_steps, seed_count, city_size, block_size
      character(len=256) :: output_folder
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

         if (trimmed_arg == '--rho-0' .or. trimmed_arg == '-r0') then
            call read_real_arg(k, n_args, 'rho_0', conf%rho_0)
         else if (trimmed_arg == '--alpha' .or. trimmed_arg == '-a') then
            call read_real_arg(k, n_args, 'alpha', conf%alpha)
         else if (trimmed_arg == '--magnetization' .or. trimmed_arg == '-m') then
            call read_real_arg(k, n_args, 'magnetization', conf%m)
         else if (trimmed_arg == '--temperature' .or. trimmed_arg == '-T') then
            call read_real_arg(k, n_args, 'temperature', conf%temperature)
         else if (trimmed_arg == '--time-steps' .or. trimmed_arg == '-t') then
            call read_integer_arg(k, n_args, 'time_steps', conf%time_steps)
         else if (trimmed_arg == '--seed' .or. trimmed_arg == '-s') then
            call read_integer_arg(k, n_args, 'seed', conf%seed_count)
         else if (trimmed_arg == '--city-size' .or. trimmed_arg == '-cs') then
            call read_integer_arg(k, n_args, 'city_size', conf%city_size)
         else if (trimmed_arg == '--block-size' .or. trimmed_arg == '-bs') then
            call read_integer_arg(k, n_args, 'block_size', conf%block_size)
         else if (trimmed_arg == '--output-folder' .or. trimmed_arg == '-o') then
            call read_character_arg(k, n_args, 'output_folder', conf%output_folder)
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

   subroutine read_character_arg(i, n_args, arg_name, value)
      integer, intent(inout) :: i
      integer, intent(in) :: n_args
      character(*), intent(in) :: arg_name
      character(len=256), intent(out) :: value

      i = i + 1
      if (i > n_args) call argument_error('Falta valor para ' // arg_name)
      call get_command_argument(i, value)
   end subroutine read_character_arg

end module cli_helper
