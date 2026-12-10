! claude written code where performance is improved by a x3 factor.
program main
   use iso_fortran_env, only: int8, int32, real64
   use omp_lib
   use cli_helper
   use mt19937_par
   implicit none

   integer, parameter :: dp = real64
   integer, parameter :: ik = int32
   integer, parameter :: i8 = selected_int_kind(18)
   integer, parameter :: n_metrics = 6

   integer(ik), parameter :: city_size   = 60_ik
   integer(ik), parameter :: block_size  = 10_ik
   integer(ik), parameter :: block_count = city_size/block_size
   integer(ik), parameter :: block_cells = block_size*block_size   ! H = 100

   type(simulation_config) :: config
   integer(ik) :: s, occuppied_count
   character(len=10) :: temp_val, rho_0_val, alpha_val
   real(dp), allocatable :: metrics(:,:)

   config = parse_arguments()

   write(temp_val,  '(F5.3)') config%temperature
   write(rho_0_val, '(F5.3)') config%rho_0
   write(alpha_val, '(F5.3)') config%alpha

   occuppied_count = int(config%rho_0*city_size*city_size, ik)
   allocate(metrics(config%seed_count, n_metrics))

   write(*, *) 'T=', config%temperature, ' rho0=', config%rho_0, &
               ' alpha=', config%alpha, ' m=', config%m

   !$omp parallel do default(none) schedule(dynamic) &
   !$omp   shared(config, metrics, occuppied_count) &
   !$omp   private(s)
   do s = 1, config%seed_count
      call run_one_realization(s, config, occuppied_count, metrics(s, :))
   end do
   !$omp end parallel do

   open(11, file='data/heterogeneity-rho='//trim(rho_0_val)// &
                 '-alpha='//trim(alpha_val)// &
                 '-T='//trim(temp_val)//'.dat', action='write')
   write(11, '(A)') '# H  U_star  L_star  b  rho_min  rho_max'
   do s = 1, config%seed_count
      write(11, '(6F14.8)') metrics(s, :)
   end do
   close(11)

   deallocate(metrics)

contains

   subroutine run_one_realization(seed_id, conf, occ_count, metrics_out)
      integer(ik),              intent(in)  :: seed_id, occ_count
      type(simulation_config),  intent(in)  :: conf
      real(dp), dimension(:),   intent(out) :: metrics_out

      logical,     dimension(city_size, city_size) :: occ
      integer(ik), dimension(4, 2)                 :: dirs
      integer(ik), dimension(:, :), allocatable    :: positions
      integer(ik), dimension(2) :: selected_position
      integer(ik) :: i, t, n, selected_index
      real(dp)    :: probability
      type(mt19937_state) :: state
      integer(ik) :: cnt(block_count, block_count), na, nb, bx, by
      real(dp)    :: ptab(0:block_cells, 0:block_cells), p_same
      integer, parameter :: ns = city_size*city_size
      logical(1)  :: o(0:ns-1)
      integer(ik) :: nbr(0:3, 0:ns-1), blk(0:ns-1), c1(0:block_count*block_count-1)
      integer(ik), allocatable :: pos(:)
      integer(ik) :: x, y, a, b, ka, kb, k
      integer(i8) :: rs, r

      dirs = reshape([1_ik, 0_ik, -1_ik, 0_ik, 0_ik, 1_ik, 0_ik, -1_ik], [4, 2])
      call state%init_genrand(12345 + seed_id)

      allocate(positions(occ_count, 2))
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

      do by = 1, block_count
         do bx = 1, block_count
            cnt(bx, by) = count(occ(block_size*(bx-1)+1:block_size*bx, block_size*(by-1)+1:block_size*by))
         end do
      end do
      ! tabla de probabilidades: solo depende de (n_a, n_b)
      do nb = 0, block_cells - 1
         do na = 1, block_cells
            ptab(na, nb) = accept_prob(gain_function(na, nb, conf), conf%temperature)
         end do
      end do
      p_same = accept_prob(0.0_dp, conf%temperature)

      do y = 0, city_size-1
         do x = 0, city_size-1
            k = x + city_size*y
            o(k) = occ(x+1, y+1)
            blk(k) = x/block_size + block_count*(y/block_size)
            nbr(0,k) = modulo(x+1,city_size) + city_size*y
            nbr(1,k) = modulo(x-1,city_size) + city_size*y
            nbr(2,k) = x + city_size*modulo(y+1,city_size)
            nbr(3,k) = x + city_size*modulo(y-1,city_size)
         end do
      end do
      c1 = reshape(cnt, [block_count*block_count])
      allocate(pos(0:occ_count-1))
      do i = 1, occ_count
         pos(i-1) = positions(i,1)-1 + city_size*(positions(i,2)-1)
      end do
      rs = 88172645463325252_i8 + 7919_i8*seed_id

      do t = 1, conf%time_steps
         do n = 1, occ_count
            ! xorshift64
            rs = ieor(rs, ishft(rs, 13)); rs = ieor(rs, ishft(rs, -7)); rs = ieor(rs, ishft(rs, 17))
            r = ishft(rs, -32)
            k = int(ishft(r*(4_i8*occ_count), -32), ik)
            selected_index = k/4
            a = pos(selected_index)
            b = nbr(iand(k,3), a)
            if (o(b)) cycle
            ka = blk(a); kb = blk(b)
            if (ka == kb) then
               probability = p_same
            else
               probability = ptab(c1(ka), c1(kb))
            end if
            rs = ieor(rs, ishft(rs, 13)); rs = ieor(rs, ishft(rs, -7)); rs = ieor(rs, ishft(rs, 17))
            if (real(ishft(rs, -11), dp)*2.0_dp**(-53) < probability) then
               pos(selected_index) = b
               o(b) = .true.
               o(a) = .false.
               c1(ka) = c1(ka) - 1
               c1(kb) = c1(kb) + 1
            end if
         end do
      end do
      do y = 0, city_size-1
         do x = 0, city_size-1
            occ(x+1, y+1) = o(x + city_size*y)
         end do
      end do

      call compute_all_metrics(occ, conf, metrics_out)
      deallocate(positions)
   end subroutine run_one_realization


   ! ==================================================================
   ! Métricas: H, U*, L*, b, rho_min, rho_max
   ! ==================================================================
   subroutine compute_all_metrics(occ, conf, metrics_out)
      logical, dimension(city_size, city_size), intent(in)  :: occ
      type(simulation_config),                  intent(in)  :: conf
      real(dp), dimension(:),                   intent(out) :: metrics_out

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

      mean_rho = sum(rho_b) / real(block_count*block_count, dp)
      var_rho  = sum((rho_b - mean_rho)**2) / real(block_count*block_count, dp)

      ! 1) H = Var(ρ_b) / [ρ_0(1-ρ_0)/H]
      expected_var = mean_rho*(1.0_dp - mean_rho) / real(block_cells, dp)
      if (expected_var > 1e-14_dp) then
         metrics_out(1) = var_rho / expected_var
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
         metrics_out(2) = sum_u / (n_dp * mean_rho)
         metrics_out(3) = sum_l / (n_dp * mean_rho)
      else
         metrics_out(2) = 0.0_dp
         metrics_out(3) = 0.0_dp
      end if

      ! 4) Coeficiente de bimodalidad (Sarle's)
      !    b = (g1² + 1) / (g2 + 3(n-1)²/((n-2)(n-3)))
      !    Umbral: b > 5/9 ≈ 0.5555 → bimodal
      m2 = var_rho
      m3 = sum((rho_b - mean_rho)**3) / n_dp
      m4 = sum((rho_b - mean_rho)**4) / n_dp
      if (m2 > 1e-14_dp) then
         g1 = m3 / (m2**1.5_dp)
         g2 = m4 / (m2**2) - 3.0_dp
      else
         g1 = 0.0_dp
         g2 = 0.0_dp
      end if
      n_blocks = block_count*block_count
      n_dp23   = 3.0_dp*real(n_blocks-1, dp)**2 / &
                 (real(n_blocks-2, dp)*real(n_blocks-3, dp))
      metrics_out(4) = (g1**2 + 1.0_dp) / (g2 + n_dp23)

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
                / real(block_cells, dp)
   end function get_block_density

   function get_block_pos(position) result(position_block_pos)
      integer(kind=ik), dimension(2), intent(in) :: position
      integer(kind=ik), dimension(2) :: position_block_pos
      position_block_pos(:) = ((position(:) - 1)/block_size) + 1
   end function get_block_pos


   real(dp) function gain_function(na, nb, conf) result(G)
      integer(ik), intent(in) :: na, nb
      type(simulation_config), intent(in) :: conf
      real(dp) :: rho_a, rho_b, rho_a_p, rho_b_p, n_inv, dL, dU

      n_inv = 1.0_dp / real(block_cells, dp)
      rho_a = na / real(block_cells, dp)
      rho_b = nb / real(block_cells, dp)
      rho_a_p = rho_a - n_inv
      rho_b_p = rho_b + n_inv
      dL = real(block_cells, dp) * ( &
             l_integral(rho_a_p, conf%m) - l_integral(rho_a, conf%m) + &
             l_integral(rho_b_p, conf%m) - l_integral(rho_b, conf%m) )
      dU = real(block_cells, dp) * ( &
             (rho_a_p*utility_function(rho_a_p, conf%m) - rho_a*utility_function(rho_a, conf%m)) + &
             (rho_b_p*utility_function(rho_b_p, conf%m) - rho_b*utility_function(rho_b, conf%m)) )
      G = (1.0_dp - conf%alpha)*dL + conf%alpha*dU
   end function gain_function

   real(dp) function accept_prob(G, T) result(p)
      real(dp), intent(in) :: G, T
      if (T > 0.0_dp) then
         p = 1.0_dp/(1.0_dp + exp(-G/T))
      else if (abs(G) < 1.0e-10_dp) then
         p = 0.5_dp
      else
         p = merge(1.0_dp, 0.0_dp, G > 0.0_dp)
      end if
   end function accept_prob

end program main