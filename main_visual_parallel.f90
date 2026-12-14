program main
   use iso_fortran_env, only: int8, int32, real64
   use omp_lib
   use cli_helper
   use mt19937_par
   implicit none

   integer, parameter :: dp = real64
   integer, parameter :: ik = int32
   integer, parameter :: n_metrics = 6

   integer(ik), parameter :: city_size = 60_ik
   integer(ik), parameter :: block_size = 10_ik
   integer(ik), parameter :: block_count = city_size/block_size
   integer(ik), parameter :: block_cells = block_size*block_size   ! H = 100

   type(simulation_config) :: config
   integer(ik) :: s, occuppied_count
   character(len=10) :: temp_val, rho_0_val, alpha_val
   real(dp), allocatable :: metrics(:, :)

   config = parse_arguments()

   write (temp_val, '(F5.3)') config%temperature
   write (rho_0_val, '(F5.3)') config%rho_0
   write (alpha_val, '(F5.3)') config%alpha

   occuppied_count = int(config%rho_0*city_size*city_size, ik)
   allocate (metrics(config%seed_count, n_metrics))

   write (*, *) 'T=', config%temperature, ' rho0=', config%rho_0, &
      ' alpha=', config%alpha, ' m=', config%m

   !$omp parallel do default(none) schedule(dynamic) &
   !$omp   shared(config, metrics, occuppied_count) &
   !$omp   private(s)
   do s = 1, config%seed_count
      call run_one_realization(s, config, occuppied_count, metrics(s, :))
   end do
   !$omp end parallel do

   open (11, file='data/heterogeneity-rho='//trim(rho_0_val)// &
         '-alpha='//trim(alpha_val)// &
         '-T='//trim(temp_val)//'.dat', action='write')
   write (11, '(A)') '# H  U_star  L_star  b  rho_min  rho_max'
   do s = 1, config%seed_count
      write (11, '(6F14.8)') metrics(s, :)
   end do
   close (11)

   deallocate (metrics)

contains

   subroutine run_one_realization(seed_id, conf, occ_count, metrics_out)
      integer(ik), intent(in)  :: seed_id, occ_count
      type(simulation_config), intent(in)  :: conf
      real(dp), dimension(:), intent(out) :: metrics_out

      logical, dimension(city_size, city_size) :: occ
      integer(ik), dimension(4, 2)                 :: dirs
      integer(ik), dimension(:, :), allocatable    :: positions
      integer(ik), dimension(2) :: selected_position, direction, next_position
      integer(ik) :: i, t, n, selected_index
      real(dp)    :: gain, probability
      character(len=20) :: filename
      type(mt19937_state) :: state

      dirs = reshape([1_ik, 0_ik, -1_ik, 0_ik, 0_ik, 1_ik, 0_ik, -1_ik], [4, 2])
      call state%init_genrand(12345 + seed_id)

      allocate (positions(occ_count, 2))
      occ = .false.

      do i = 1, occ_count
         do
            selected_position(:) = (/int(state%grnd_0_1_half_open()*city_size, ik) + 1_ik, &
                                     int(state%grnd_0_1_half_open()*city_size, ik) + 1_ik/)
            if (.not. occ(selected_position(1), selected_position(2))) then
               occ(selected_position(1), selected_position(2)) = .true.
               positions(i, 1) = selected_position(1)
               positions(i, 2) = selected_position(2)
               exit
            end if
         end do
      end do

      do t = 1, conf%time_steps
         do n = 1, occ_count
            selected_index = int(state%grnd_0_1_half_open()*occ_count, ik) + 1_ik
            selected_position(:) = positions(selected_index, :)

            direction(:) = dirs(int(state%grnd_0_1_half_open()*4._dp, ik) + 1_ik, :)
            next_position(:) = selected_position(:) + direction(:)
            next_position(:) = modulo(next_position(:) - 1_ik, city_size) + 1_ik
            if (occ(next_position(1), next_position(2))) cycle

            gain = gain_function(occ, selected_position, next_position, conf)

            if (conf%temperature > 0.0_dp) then
               probability = 1._dp/(1._dp + exp(-gain/conf%temperature))
            else if (abs(gain) < 1.0e-10_dp) then
               probability = 0.5_dp
            else if (gain > 0.0_dp) then
               probability = 1.0_dp
            else
               probability = 0.0_dp
            end if

            if (probability == 0.0_dp) cycle

            if (probability == 1.0_dp .or. state%grnd_0_1_half_open() < probability) then
               positions(selected_index, :) = next_position(:)
               occ(next_position(1), next_position(2)) = .true.
               occ(selected_position(1), selected_position(2)) = .false.
            end if
         end do
         
         ! if (mod(t, 1_ik) == 0_ik) then
         write(filename, '(I0)') t
         call write_city_positions(10+seed_id, occ, './data/visualizer/city_positions_seed-t='//trim(filename)//'.dat')
         ! end if
      end do

      ! call compute_all_metrics(occ, conf, metrics_out)
      deallocate (positions)
   end subroutine run_one_realization

   ! ==================================================================
   ! Métricas: H, U*, L*, b, rho_min, rho_max
   ! ==================================================================
   subroutine compute_all_metrics(occ, conf, metrics_out)
      logical, dimension(city_size, city_size), intent(in)  :: occ
      type(simulation_config), intent(in)  :: conf
      real(dp), dimension(:), intent(out) :: metrics_out

      real(dp), dimension(block_count, block_count) :: rho_b
      real(dp) :: mean_rho, var_rho, expected_var
      real(dp) :: m2, m3, m4, g1, g2, n_dp, n_dp23
      real(dp) :: sum_u, sum_l
      integer(ik) :: bx, by, n_blocks

      do bx = 1, block_count
         do by = 1, block_count
            rho_b(bx, by) = get_block_density(occ, (/bx, by/))
         end do
      end do

      mean_rho = sum(rho_b)/real(block_count*block_count, dp)
      var_rho = sum((rho_b - mean_rho)**2)/real(block_count*block_count, dp)

      ! 1) H = Var(ρ_b) / [ρ_0(1-ρ_0)/H]
      expected_var = mean_rho*(1.0_dp - mean_rho)/real(block_cells, dp)
      if (expected_var > 1e-14_dp) then
         metrics_out(1) = var_rho/expected_var
      else
         metrics_out(1) = 1.0_dp
      end if

      ! 2) U* = (Σ_q ρ_q u(ρ_q)) / (Q·ρ_0)
      ! 3) L* = (Σ_q ℓ(ρ_q))     / (Q·ρ_0)
      sum_u = 0.0_dp
      sum_l = 0.0_dp
      do bx = 1, block_count
         do by = 1, block_count
            sum_u = sum_u + rho_b(bx, by)*utility_function(rho_b(bx, by), conf%m)
            sum_l = sum_l + l_integral(rho_b(bx, by), conf%m)
         end do
      end do
      n_dp = real(block_count*block_count, dp)
      if (mean_rho > 1e-14_dp) then
         metrics_out(2) = sum_u/(n_dp*mean_rho)
         metrics_out(3) = sum_l/(n_dp*mean_rho)
      else
         metrics_out(2) = 0.0_dp
         metrics_out(3) = 0.0_dp
      end if

      ! 4) Coeficiente de bimodalidad (Sarle's)
      !    b = (g1² + 1) / (g2 + 3(n-1)²/((n-2)(n-3)))
      !    Umbral: b > 5/9 ≈ 0.5555 → bimodal
      m2 = var_rho
      m3 = sum((rho_b - mean_rho)**3)/n_dp
      m4 = sum((rho_b - mean_rho)**4)/n_dp
      if (m2 > 1e-14_dp) then
         g1 = m3/(m2**1.5_dp)
         g2 = m4/(m2**2) - 3.0_dp
      else
         g1 = 0.0_dp
         g2 = 0.0_dp
      end if
      n_blocks = block_count*block_count
      n_dp23 = 3.0_dp*real(n_blocks - 1, dp)**2/ &
               (real(n_blocks - 2, dp)*real(n_blocks - 3, dp))
      metrics_out(4) = (g1**2 + 1.0_dp)/(g2 + n_dp23)

      ! 5,6) rho_min, rho_max
      metrics_out(5) = minval(rho_b)
      metrics_out(6) = maxval(rho_b)
   end subroutine compute_all_metrics

   ! ==================================================================
   ! Utilidad individual (paper Grauwin 2009, Fig. 2) — pico en 0.5
   ! ==================================================================
   real(dp) function utility_function(rho, m) result(u)
      real(dp), intent(in) :: rho, m
      if (rho <= 0.5_dp) then
         u = 2.0_dp*rho
      else
         u = m + 2.0_dp*(1.0_dp - m)*(1.0_dp - rho)
      end if
   end function utility_function

   subroutine write_city_positions(unit, occ, filename)
      integer(ik), intent(in) :: unit
      logical, dimension(:, :), intent(in) :: occ
      character(len=*), intent(in) :: filename
      integer(ik) :: x, y
      open (unit, file=filename, action='write')
      do y = 1, size(occ, 2)
         do x = 1, size(occ, 1)
            if (occ(x, y)) then
               write (unit, '(I0, A,  I0)') x, ' ', y
            end if
         end do
      end do
      close (unit)
   end subroutine write_city_positions

   ! ==================================================================
   ! ℓ(ρ) = ∫₀^ρ u(ρ') dρ'   (Eq. 5 del paper)
   ! ==================================================================
   real(dp) function l_integral(rho, m) result(l)
      real(dp), intent(in) :: rho, m
      if (rho <= 0.5_dp) then
         l = rho**2
      else
         l = -0.5_dp + 2.0_dp*rho - rho**2 + m*(rho - 0.5_dp)**2
      end if
   end function l_integral

   real(dp) function get_block_density(cells, block_position) result(density)
      logical, dimension(city_size, city_size), intent(in) :: cells
      integer(ik), dimension(2), intent(in) :: block_position
      density = count(cells(block_size*(block_position(1) - 1) + 1:block_size*(block_position(1)), &
                            block_size*(block_position(2) - 1) + 1:block_size*(block_position(2)))) &
                /real(block_cells, dp)
   end function get_block_density

   function get_block_pos(position) result(position_block_pos)
      integer(kind=ik), dimension(2), intent(in) :: position
      integer(kind=ik), dimension(2) :: position_block_pos
      position_block_pos(:) = ((position(:) - 1)/block_size) + 1
   end function get_block_pos

   ! ==================================================================
   ! G = ΔV = (1-α)·ΔL + α·ΔU   (detallado balance w.r.t. exp(V/T))
   ! ==================================================================
   real(dp) function gain_function(occ, actual_position, next_position, conf) result(G)
      logical, dimension(city_size, city_size), intent(in) :: occ
      integer(ik), dimension(2), intent(in) :: actual_position, next_position
      integer(ik), dimension(2) :: blk_a, blk_b
      type(simulation_config), intent(in) :: conf
      real(dp) :: rho_a, rho_b, rho_a_p, rho_b_p, n_inv
      real(dp) :: dL, dU

      blk_a = get_block_pos(actual_position)
      blk_b = get_block_pos(next_position)

      if (blk_a(1) == blk_b(1) .and. blk_a(2) == blk_b(2)) then
         G = 0.0_dp
         return
      end if

      rho_a = get_block_density(occ, blk_a)
      rho_b = get_block_density(occ, blk_b)
      n_inv = 1.0_dp/real(block_cells, dp)

      rho_a_p = rho_a - n_inv     ! bloque de salida tras el movimiento
      rho_b_p = rho_b + n_inv     ! bloque de llegada tras el movimiento

      ! ΔL = H·[ℓ(ρ_a')−ℓ(ρ_a) + ℓ(ρ_b')−ℓ(ρ_b)]
      dL = real(block_cells, dp)*( &
           l_integral(rho_a_p, conf%m) - l_integral(rho_a, conf%m) + &
           l_integral(rho_b_p, conf%m) - l_integral(rho_b, conf%m))

      ! ΔU = H·[(ρ_a'·u_a' − ρ_a·u_a) + (ρ_b'·u_b' − ρ_b·u_b)]
      dU = real(block_cells, dp)*( &
           (rho_a_p*utility_function(rho_a_p, conf%m) - &
            rho_a*utility_function(rho_a, conf%m)) + &
           (rho_b_p*utility_function(rho_b_p, conf%m) - &
            rho_b*utility_function(rho_b, conf%m)))

      G = (1.0_dp - conf%alpha)*dL + conf%alpha*dU
   end function gain_function

end program main
