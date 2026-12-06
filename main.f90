program main
   use iso_fortran_env, only: int8, int32, real64
   use cli_helper
   use mt19937_par
   implicit none

   integer, parameter :: dp = real64
   integer, parameter :: ik = int32
   integer, parameter :: bk = int8

   integer(ik), parameter :: city_size = 60_ik
   integer(ik), parameter :: block_size = 10_ik
   integer(ik), parameter :: block_count = city_size/block_size
   logical, dimension(city_size, city_size) :: occuppied
   integer(ik), dimension(4, 2) :: directions = reshape([1_ik, 0_ik, -1_ik, 0_ik, 0_ik, 1_ik, 0_ik, -1_ik], [4, 2])
   integer(ik), dimension(2) :: next_position, direction, selected_position
   integer(ik), dimension(:, :), allocatable :: positions
   real(dp) :: gain, probability
   type(simulation_config) :: config
   type(mt19937_state) :: state
   integer(ik) :: i, t, n, s, occuppied_count, selected_index
   character(len=10) :: temp_val, rho_0_val, alpha_val
   config = parse_arguments()

   write(temp_val, '(F5.3)') config%temperature
   write(rho_0_val, '(F5.3)') config%rho_0
   write(alpha_val, '(F5.3)') config%alpha

   occuppied_count = int(config%rho_0*city_size*city_size, ik)
   write(*, *) '==================================='
   write(*, *) 'Running simulation with parameters:'
   write(*, *) 'Temperature: ', config%temperature
   write(*, *) 'Rho_0: ', config%rho_0
   write(*, *) 'Alpha: ', config%alpha
   write(*, *) 'Seed count: ', config%seed_count
   open(11, file='data/heterogeneity-rho='//trim(rho_0_val)//'-alpha='//trim(alpha_val)//'-T='//trim(temp_val)//'.dat', &
      action='write')
   do s = 1, config%seed_count
      allocate (positions(occuppied_count, 2))
      call state%init_genrand(12345 + s)
      occuppied(:, :) = .false.
      ! init city with rho_0 density
      do i = 1, occuppied_count
         do
            selected_position(:) = (/int(state%grnd_0_1_half_open()*city_size, ik) + 1_ik, &
                                     int(state%grnd_0_1_half_open()*city_size, ik) + 1_ik/)

            if (.not. occuppied(selected_position(1), selected_position(2))) then
               occuppied(selected_position(1), selected_position(2)) = .true.
               positions(i, 1) = selected_position(1)
               positions(i, 2) = selected_position(2)
               exit
            end if
         end do
      end do
      ! write (*, *) 'Generated ', count(occuppied), ' occupied cells'
      do t = 1, config%time_steps
         ! write(*, *) "Time step: ", t
         do n = 1, occuppied_count
            selected_index = int(state%grnd_0_1_half_open()*occuppied_count, ik) + 1_ik
            selected_position(:) = positions(selected_index, :)

            ! try to move particle at (i, j)
            direction(:) = directions(int(state%grnd_0_1_half_open()*4._dp, ik) + 1_ik, :)
            next_position(:) = selected_position(:) + direction(:)
            next_position(:) = modulo(next_position(:) - 1_ik, city_size) + 1_ik
            if (occuppied(next_position(1), next_position(2))) then
               cycle
            end if

            gain = gain_function(occuppied, selected_position, next_position, config)
            probability = 1._dp/(1._dp + exp(-gain/config%temperature))
            if (state%grnd_0_1_closed() < probability) then
               ! move particle
               positions(selected_index, :) = next_position(:)
               occuppied(next_position(1), next_position(2)) = .true.
               occuppied(selected_position(1), selected_position(2)) = .false.
            end if

         end do
      end do

      ! foreach particle try to move to a random direction, calculate probability of moving and perform movement if so
      ! call print_occupied_cells(occuppied)
      write(11, '(F10.6)') compute_block_heterogeneity(occuppied)
      deallocate (positions)
   end do
   close(11)
contains

   real(dp) function compute_block_heterogeneity(occ) result(H_index)
      logical, dimension(city_size, city_size), intent(in) :: occ
      real(dp), dimension(block_count, block_count) :: rho_b
      real(dp) :: mean_rho, var_rho, expected_var
      integer(ik) :: bx, by
      H_index = 0._dp

      do bx = 1, block_count
         do by = 1, block_count
            rho_b(bx, by) = get_block_density(occ, (/bx, by/))
         end do
      end do

      mean_rho = sum(rho_b)/real(block_count*block_count, dp)
      var_rho = sum((rho_b - mean_rho)**2)/real(block_count*block_count, dp)

      ! Varianza esperada si los bloques fueran muestras binomiales
      expected_var = mean_rho*(1.0_dp - mean_rho)/real(block_size*block_size, dp)

      if (expected_var > 1e-14_dp) then
         H_index = var_rho/expected_var
      else
         H_index = 1.0_dp
      end if
   end function compute_block_heterogeneity

   subroutine print_occupied_cells(cells)
      logical, dimension(city_size, city_size), intent(in) :: cells
      integer(ik) :: i, j

      do i = 1, city_size
         do j = 1, city_size
            if (cells(i, j)) then
               write (*, '(A)', advance='no') 'X'
            else
               write (*, '(A)', advance='no') '.'
            end if
         end do
         write (*, *)
      end do

   end subroutine print_occupied_cells

   real(dp) function get_block_density(cells, block_position) result(density)
      logical, dimension(city_size, city_size), intent(in) :: cells
      integer(ik), dimension(2), intent(in) :: block_position

      density = count(cells(block_size*(block_position(1) - 1) + 1:block_size*(block_position(1)), &
                            block_size*(block_position(2) - 1) + 1:block_size*(block_position(2))))/real(block_size*block_size, dp)

   end function get_block_density

   function get_block_pos(position) result(position_block_pos)
      integer(kind=ik), dimension(2), intent(in) :: position
      integer(kind=ik), dimension(2) :: position_block_pos

      position_block_pos(:) = ((position(:) - 1)/block_size) + 1

   end function get_block_pos

   real(kind=dp) function utility_function(rho, rho_0, m) result(utility)
      real(kind=dp), intent(in) :: rho, rho_0, m

      if (rho <= rho_0) then
         utility = 2*rho
      else
         utility = m + 2*(1 - m)*(1 - rho)
      end if

   end function utility_function

   real(dp) function gain_function(occuppied_cells, actual_position, next_position, conf) result(retval)
      logical, dimension(city_size, city_size), intent(in) :: occuppied_cells
      integer(ik), dimension(2), intent(in) :: actual_position, next_position
      integer(ik), dimension(2) :: actual_block_position, next_block_position, block_position_diff
      type(simulation_config), intent(in) :: conf
      real(dp) :: actual_block_density_pre, next_block_density_pre, n_inv

      ! calculate density per block
      ! if it changes block, calculate gain, else gain is zero
      actual_block_position = get_block_pos(actual_position)
      next_block_position = get_block_pos(next_position)
      block_position_diff(:) = next_block_position(:) - actual_block_position(:)
      if (block_position_diff(1) /= 0_ik .or. block_position_diff(2) /= 0_ik) then
         actual_block_density_pre = get_block_density(occuppied_cells, actual_block_position)
         next_block_density_pre = get_block_density(occuppied_cells, next_block_position)
         ! only matters block involved and after algebra, gain function can be expressed as following
         ! G = u(rho_b') + alpha u(rho_a') - (u(rho_a) + alpha u(rho_b))
         n_inv = 1.0_dp/real(block_size*block_size, dp)

         retval = utility_function(next_block_density_pre + n_inv, conf%rho_0, conf%m) &
                  + conf%alpha*utility_function(actual_block_density_pre - n_inv, conf%rho_0, conf%m) &
                  - utility_function(actual_block_density_pre, conf%rho_0, conf%m) &
                  - conf%alpha*utility_function(next_block_density_pre, conf%rho_0, conf%m)
      else
         retval = 0._dp
      end if
      return
   end function gain_function

   ! function get_density_per_block(cells) result(rho_per_block)
   !    logical, dimension(city_size, city_size), intent(in) :: cells
   !    real(dp), dimension(block_count, block_count) :: rho_per_block
   !    integer(ik) :: x, y, block_x, block_y

   !    rho_per_block = 0.0_dp

   !    do x = 1, city_size
   !       do y = 1, city_size
   !          if (cells(x, y)) then
   !             block_x = ((x - 1)/block_size) + 1
   !             block_y = ((y - 1)/block_size) + 1
   !             rho_per_block(block_x, block_y) = rho_per_block(block_x, block_y) + 1.0_dp
   !          end if
   !       end do
   !    end do

   !    rho_per_block = rho_per_block/(block_size*block_size)

   ! end function get_density_per_block

end program main
