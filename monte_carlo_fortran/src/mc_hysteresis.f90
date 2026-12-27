! ======================================================================
!  mc_hysteresis : cycles M(B) a temperature fixee
!
!  1. refroidissement sous B_max de T_max a T (etat sature) ;
!  2. branche descendante +B_max -> -B_max, puis ascendante.
!  Pendant le cycle, seule la dynamique locale agit (pas de renversement
!  collectif, de sur-relaxation ni d'echange entre champs) : ces mouvements
!  effaceraient les etats metastables, donc l'hysteresis.
!  H_c depend de la vitesse de balayage (n_therm_B + n_mesure_B par champ).
! ======================================================================
module mc_hysteresis
  use mc_outils
  use mc_reseau, only: reseau
  use mc_modeles
  use mc_sorties
  implicit none
  private
  public :: calculer_hysteresis

  type :: cycle_t                              ! un cycle, moyenne sur les echantillons
     logical  :: renverse = .false.            ! le cycle atteint-il -M ?
     real(dp) :: Hc = 0, eHc = 0, dec = 0, edec = 0, Mr = 0, eMr = 0, Ms = 0, eMs = 0
     real(dp) :: aire = 0, eaire = 0
     logical  :: ren_s(NS_MAX) = .false.       ! idem pour chaque site
     real(dp) :: Hc_s(NS_MAX) = 0, eHc_s(NS_MAX) = 0
  end type cycle_t

contains

  subroutine calculer_hysteresis(par, res)
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res(:)
    real(dp), allocatable :: B(:), M(:,:,:,:)     ! M(0:ns, point, iT, ech)
    type(cycle_t), allocatable :: c(:)
    integer :: it, ech, k, n, fait
    real(dp) :: conc(NS_MAX)

    if (par%modele == XY .or. par%modele == HEISENBERG) then
       if (all(par%esp(1:par%ns)%D == 0.0_dp)) write(*, '(a)') &
            '  Note : D = 0 partout. Sans anisotropie, le champ coercitif de spins XY ou', &
            '  Heisenberg est quasi nul. Donnez un D > 0 dans &materiau pour ouvrir le cycle.'
    end if
    n = par%nB
    allocate(B(2*n), M(0:NS_MAX, 2*n, par%nTh, par%n_ech), c(par%nTh))
    do k = 1, n
       B(k)     = par%B_max*(1.0_dp - 2.0_dp*real(k - 1, dp)/real(n - 1, dp))
       B(n + k) = -B(k)
    end do
    B((n + 1)/2) = 0.0_dp; B(n + (n + 1)/2) = 0.0_dp

    fait = 0
    !$omp parallel do collapse(2) schedule(dynamic) default(shared) private(it, ech)
    do it = 1, par%nTh
       do ech = 1, par%n_ech
          call un_cycle(par, res(ech), par%Th(it), B, it, ech, M(:, :, it, ech))
          !$omp critical
          fait = fait + 1
          write(*, '(3x,a,f8.2,a,i3,a,i4,a,i4,a)') 'cycle a T = ', par%Th(it), ' K, echantillon ', &
               ech, ' termine (', fait, ' /', par%nTh*par%n_ech, ')'
          flush(6)
          !$omp end critical
       end do
    end do
    !$omp end parallel do

    do it = 1, par%nTh
       call analyser_cycle(B, M(:, :, it, :), n, par%ns, c(it))
    end do
    conc = real(res(1)%nsite, dp)/res(1)%n_formules
    call ecrire(par, B, M, c, res(1)%N, res(1)%n_formules, conc)
  end subroutine calculer_hysteresis

  subroutine un_cycle(par, res, T, B, it, ech, M)
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    real(dp), intent(in)  :: T, B(:)
    integer, intent(in)   :: it, ech
    real(dp), intent(out) :: M(0:, :)
    integer, parameter :: N_FROID = 40
    type(etat) :: e
    integer :: i, k, a
    real(dp) :: Tk, T0

    call creer_etat(e, par, res, 3000000 + it + NTH_MAX*ech)
    e%hB = MUB_KB*B(1)
    ! refroidissement sous champ, avec les mouvements collectifs
    T0 = max(par%T(par%nT), T)
    do k = 0, N_FROID
       Tk = T0*(T/T0)**(real(k, dp)/N_FROID)
       e%beta = 1.0_dp/Tk
       e%E = energie_totale(e, par, res)
       do i = 1, max(20, par%n_therm/20)
          call balayage(e, par, res)
          if (modulo(i, 10) == 0) call regler_pas(e)
       end do
    end do

    e%locale = .true.
    M = 0.0_dp
    do k = 1, size(B)
       e%hB = MUB_KB*B(k)
       e%E = energie_totale(e, par, res)
       do i = 1, par%n_therm_B
          call balayage(e, par, res)
          if (modulo(i, 10) == 0) call regler_pas(e)
       end do
       do i = 1, par%n_mesure_B
          call balayage(e, par, res)
          call ajouter(M(:, k))
       end do
       M(0, k) = M(0, k)/(real(par%n_mesure_B, dp)*res%n_formules)
       do a = 1, NS_MAX
          M(a, k) = M(a, k)/(real(par%n_mesure_B, dp)*max(res%nsite(a), 1))
       end do
    end do

  contains

    subroutine ajouter(som)
      real(dp), intent(inout) :: som(0:)
      real(dp) :: Mv(e%nc, NS_MAX)
      integer :: b_
      call aimantations(e, par, res, Mv)
      som(0) = som(0) + composante_h(e, sum(Mv, dim=2))
      do b_ = 1, par%ns
         som(b_) = som(b_) + composante_h(e, Mv(:, b_))
      end do
    end subroutine ajouter

  end subroutine un_cycle

  subroutine analyser_cycle(B, Ms_, n, ns, c)
    ! Par echantillon, puis moyenne et erreur standard.
    real(dp), intent(in) :: B(:), Ms_(0:,:,:)      ! Ms_(0,...) = M totale
    integer, intent(in) :: n, ns
    type(cycle_t), intent(out) :: c
    integer :: ech, i0, ne, a
    logical :: ok1, ok2
    real(dp), allocatable :: Hc(:), dec(:), Mr(:), Ms(:), aire(:)
    real(dp) :: b1, b2, M(2*n, size(Ms_, 3))
    M = Ms_(0, :, :)
    ne = size(M, 2); i0 = (n + 1)/2
    allocate(Hc(ne), dec(ne), Mr(ne), Ms(ne), aire(ne))
    c%renverse = .true.
    do ech = 1, ne
       call annulation(B(1:n), M(1:n, ech), b1, ok1)
       call annulation(B(n+1:2*n), M(n+1:2*n, ech), b2, ok2)
       if (.not. (ok1 .and. ok2)) c%renverse = .false.
       Hc(ech)  = 0.5_dp*(b2 - b1)
       dec(ech) = 0.5_dp*(b2 + b1)
       Mr(ech)  = 0.5_dp*(M(i0, ech) - M(n + i0, ech))
       Ms(ech)  = 0.5_dp*(M(1, ech) - M(n, ech))
       ! aire = integrale de (M_desc - M_asc) dB, en J/mol
       aire(ech) = NA_MUB*(B(1) - B(2))*(trapeze(M(1:n, ech)) - trapeze(M(n+1:2*n, ech)))
    end do
    call moyenne_erreur(Hc, c%Hc, c%eHc);  call moyenne_erreur(dec, c%dec, c%edec)
    call moyenne_erreur(Mr, c%Mr, c%eMr);  call moyenne_erreur(Ms, c%Ms, c%eMs)
    call moyenne_erreur(aire, c%aire, c%eaire)
    do a = 1, ns
       c%ren_s(a) = .true.
       do ech = 1, ne
          call annulation(B(1:n), Ms_(a, 1:n, ech), b1, ok1)
          call annulation(B(n+1:2*n), Ms_(a, n+1:2*n, ech), b2, ok2)
          if (.not. (ok1 .and. ok2)) c%ren_s(a) = .false.
          Hc(ech) = 0.5_dp*(b2 - b1)
       end do
       call moyenne_erreur(Hc, c%Hc_s(a), c%eHc_s(a))
    end do
  end subroutine analyser_cycle

  pure function trapeze(y) result(s)
    real(dp), intent(in) :: y(:)
    real(dp) :: s
    s = sum(y) - 0.5_dp*(y(1) + y(size(y)))
  end function trapeze

  pure subroutine annulation(B, M, Bz, ok)
    ! Champ de retournement : passage de M par zero, interpole. S'il y en a
    ! plusieurs, on retient le plus abrupt (le saut de retournement et non le
    ! lent changement de signe d'un sous-reseau aligne par un champ intense).
    ! ok = .false. si M garde le meme signe aux deux bouts de la branche.
    real(dp), intent(in) :: B(:), M(:)
    real(dp), intent(out) :: Bz
    logical, intent(out) :: ok
    integer :: k
    real(dp) :: saut
    Bz = 0.0_dp; saut = 0.0_dp
    ok = M(1)*M(size(M)) < 0.0_dp
    if (.not. ok) return
    do k = 2, size(M)
       if (M(k)*M(k-1) > 0.0_dp .or. abs(M(k) - M(k-1)) <= saut) cycle
       saut = abs(M(k) - M(k-1))
       Bz = B(k-1) + (B(k) - B(k-1))*M(k-1)/(M(k-1) - M(k))
    end do
  end subroutine annulation

  ! --------------------------------------------------------------------
  subroutine ecrire(par, B, M, c, N, n_formules, conc)
    type(parametres), intent(in) :: par
    real(dp), intent(in) :: B(:), M(0:,:,:,:), conc(:)
    type(cycle_t), intent(in) :: c(:)
    integer, intent(in) :: N, n_formules
    real(dp) :: x(0:NS_MAX), ex(0:NS_MAX)
    integer :: u, it, k, a

    call ouvrir(par, 'hysteresis.dat', u)
    write(u, '(a)') '# Cycles d''hysteresis, un bloc par temperature (gnuplot : index)'
    write(u, '(a)') '# Aimantation parallele au champ : M en mu_B/formule, m_site en mu_B/site'
    write(u, '(a)') '# branche 1 : +B_max -> -B_max ; branche 2 : -B_max -> +B_max'
    do it = 1, par%nTh
       if (it > 1) write(u, '(/)')
       write(u, '(a,i0,a,f9.3,a)') '# index ', it - 1, ' : T = ', par%Th(it), ' K'
       write(u, '(a)', advance='no') '# B(T)  M  err  branche'
       do a = 1, par%ns
          write(u, '(3a)', advance='no') '  m_', trim(par%esp(a)%nom), '  err'
       end do
       write(u, *)
       do k = 1, size(B)
          do a = 0, par%ns
             call moyenne_erreur(M(a, k, it, :), x(a), ex(a))
          end do
          write(u, FMT_DAT) B(k), x(0), ex(0), merge(1.0_dp, 2.0_dp, k <= par%nB), &
               (x(a), ex(a), a = 1, par%ns)
       end do
    end do
    close(u)

    call ouvrir(par, 'coercitivite.dat', u)
    write(u, '(a)') '# H_c, M_r, M(B_max) et aire du cycle en fonction de T'
    write(u, '(a)') '# NaN : B_max ne suffit pas a renverser l''aimantation'
    write(u, '(a)', advance='no') '# T(K)  H_c(T)  err  M_r(mu_B/formule)  err  M(B_max)  err'// &
         '  aire(J/mol)  err  decalage(T)  err'
    do a = 1, par%ns
       write(u, '(3a)', advance='no') '  H_c_', trim(par%esp(a)%nom), '(T)  err'
    end do
    write(u, *)
    do it = 1, par%nTh
       write(u, FMT_DAT) par%Th(it), nan_si([c(it)%Hc, c(it)%eHc, c(it)%Mr, c(it)%eMr, c(it)%Ms, &
            c(it)%eMs, c(it)%aire, c(it)%eaire, c(it)%dec, c(it)%edec], .not. c(it)%renverse), &
            (nan_si([c(it)%Hc_s(a), c(it)%eHc_s(a)], .not. c(it)%ren_s(a)), a = 1, par%ns)
    end do
    close(u)

    call ouvrir(par, 'resume.txt', u)
    call resume(u); close(u)
    call resume(6)
    call figures()

  contains

    pure logical function present_(ia)
      integer, intent(in) :: ia
      present_ = par%esp(ia)%S > 0.0_dp .and. conc(ia) > 0.0_dp
    end function present_

    subroutine resume(v)
      integer, intent(in) :: v
      write(v, '(/,a)') '=============== HYSTERESIS ==============='
      call afficher_parametres(v, par, N, n_formules, conc)
      write(v, '(a,f0.2,a,i0,a)') '  B_max = ', par%B_max, ' T, ', par%nB, ' points par branche'
      write(v, '(a,i0,a,i0,a)') '  MCS par champ : ', par%n_therm_B, ' + ', par%n_mesure_B, &
           '   (H_c depend de cette vitesse de balayage)'
      write(v, '(/,a)') '    T (K)     H_c (T)     +-     M_r (mu_B/f.)   +-     M(B_max)   aire (J/mol)'
      do it = 1, par%nTh
         if (c(it)%renverse) then
            write(v, '(f9.2,f12.3,f9.3,f13.4,f10.4,f12.4,f14.3)') par%Th(it), c(it)%Hc, c(it)%eHc, &
                 c(it)%Mr, c(it)%eMr, c(it)%Ms, c(it)%aire
         else
            write(v, '(f9.2,a)') par%Th(it), '   B_max insuffisant : l''aimantation ne se renverse pas'
         end if
      end do
      write(v, '(/,a)') '  Champ coercitif de chaque site, H_c (T) :'
      write(v, '(a)', advance='no') '    T (K)'
      do a = 1, par%ns
         if (present_(a)) write(v, '(a13)', advance='no') trim(par%esp(a)%nom)
      end do
      write(v, *)
      do it = 1, par%nTh
         write(v, '(f9.2)', advance='no') par%Th(it)
         do a = 1, par%ns
            if (.not. present_(a)) cycle
            if (c(it)%ren_s(a)) then
               write(v, '(f13.3)', advance='no') c(it)%Hc_s(a)
            else
               write(v, '(a13)', advance='no') '> B_max'
            end if
         end do
         write(v, *)
      end do
      if (any([(present_(a) .and. .not. all(c%ren_s(a)), a = 1, par%ns)])) then
         write(v, '(/,a)') '  Note : "> B_max" = ce site ne se retourne pas, le cycle est mineur et le H_c de'
         write(v, '(a)')   '  M totale n''est pas le vrai champ coercitif. Augmenter B_max.'
      end if
      if (any(c%renverse .and. c%Hc < -0.5_dp*(B(1) - B(2)))) then
         write(v, '(/,a)') '  Note : H_c ou M_r negatif = cycle central inverse. En revenant de +B_max, M change'
         write(v, '(a)')   '  de signe avant B = 0 : un sous-reseau se retourne plus tot que les autres (cycle'
         write(v, '(a)')   '  triple, frequent pour un ferrimagnetique). Se fier alors aux H_c par site.'
      end if
      if (par%modele == POTTS .and. par%q > 2) write(v, '(a)') &
           '  Note : pour q > 2, +B et -B ne sont pas equivalents ; le cycle n''est pas symetrique.'
      if (par%n_ech == 1) write(v, '(a)') '  Note : n_ech = 1, barres d''erreur non calculees (0).'
      write(v, '(a,/)') '=========================================='
    end subroutine resume

    subroutine figures()
      integer :: j, nb, k_
      call ouvrir(par, 'tracer.gp', u)
      call entete_gnuplot(u, par)
      write(u, '(a)') 'set xzeroaxis lc rgb "#666666" lt 1 lw 0.5'
      write(u, '(a)') 'set yzeroaxis lc rgb "#666666" lt 1 lw 0.5'
      write(u, '(a)') 'set xlabel "B (T)"'
      write(u, '(a,f0.4,a,f0.4,a)') 'set xrange [-', par%B_max, ':', par%B_max, ']'

      ! 1. cycles de l'aimantation totale (6 temperatures au plus)
      write(u, '(/,a)') 'set output "01_cycles.png"'
      write(u, '(a)') 'set ylabel "M (μ_B/formule)"'
      nb = min(6, par%nTh)
      do j = 1, nb
         k_ = indice(j, nb, par%nTh)
         write(u, '(a)', advance='no') merge('plot ', '     ', j == 1)
         write(u, '(a,i0,a,i0,6a)', advance='no') ' "hysteresis.dat" index ', k_ - 1, &
              ' using 1:2 with linespoints ps 0.9 pt ', FORME_SERIE(j), ' lc rgb "', &
              RAMPE(indice(j, nb, 8)), '" title "', trim(texte(par%Th(k_))), ' K"'
         if (j < nb) write(u, '(a)') ', \'
      end do
      write(u, *)

      ! 2. cycle de chaque site, une figure par temperature
      do j = 1, nb
         k_ = indice(j, nb, par%nTh)
         write(u, '(/,3a)') 'set output "02_cycle_sites_', trim(texte(par%Th(k_))), 'K.png"'
         write(u, '(a)') 'set ylabel "m par site (μ_B/site), M (μ_B/formule)"'
         write(u, '(3a)') 'set title "T = ', trim(texte(par%Th(k_))), ' K" font ",22" tc rgb "#444444"'
         write(u, '(a,i0,a)', advance='no') 'plot "hysteresis.dat" index ', k_ - 1, &
              ' using 1:2 with lines lc rgb "#191919" lw 1.3 dt 2 title "M totale"'
         do a = 1, par%ns
            if (.not. present_(a)) cycle
            write(u, '(a)') ', \'
            write(u, '(a,i0,a,i0,3a,i0,3a)', advance='no') '     "hysteresis.dat" index ', k_ - 1, &
                 ' using 1:', 3 + 2*a, ' with linespoints ps 0.9 lc rgb "', COUL(a), '" pt ', FORME(a), &
                 ' title "', trim(par%esp(a)%nom), '"'
         end do
         write(u, *)
      end do
      write(u, '(a)') 'unset title'

      ! 3-4. champ coercitif et remanence
      if (par%nTh > 1) then
         write(u, '(a)') 'set xlabel "T (K)"'
         write(u, '(a,f0.3,a)') 'set xrange [0:', 1.05_dp*par%Th(par%nTh), ']'
         if (any(c%renverse)) then
            write(u, '(/,a)') 'set output "03_champ_coercitif.png"'
            write(u, '(a)') 'set ylabel "H_c (T)"'
            write(u, '(a)', advance='no') 'plot "coercitivite.dat" using 1:2:3 with yerrorlines lc rgb "#191919" '// &
                 'pt 7 ps 1.1 dt 2 title "M totale"'
            do a = 1, par%ns
               if (.not. present_(a) .or. .not. any(c%ren_s(a))) cycle
               write(u, '(a)') ', \'
               write(u, '(a,i0,a,i0,3a,i0,3a)', advance='no') '     "" using 1:', 10 + 2*a, ':', 11 + 2*a, &
                    ' with yerrorlines lc rgb "', COUL(a), '" pt ', FORME(a), ' ps 1.2 title "', &
                    trim(par%esp(a)%nom), '"'
            end do
            write(u, *)
            write(u, '(/,a)') 'set output "04_remanence.png"'
            write(u, '(a)') 'set ylabel "M_r (μ_B/formule)"'
            write(u, '(a)') 'plot "coercitivite.dat" using 1:4:5 with yerrorlines lc rgb "#257de0" pt 7 ps 1.1 notitle'
         end if
      end if
      write(u, '(a)') 'unset output'
      close(u)
    end subroutine figures

  end subroutine ecrire

  pure function indice(j, nb, n) result(k)
    ! j-eme de nb indices regulierement espaces entre 1 et n
    integer, intent(in) :: j, nb, n
    integer :: k
    k = n
    if (nb > 1) k = 1 + nint(real((j - 1)*(n - 1), dp)/real(nb - 1, dp))
  end function indice

  elemental function nan_si(x, absent) result(y)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    real(dp), intent(in) :: x
    logical, intent(in) :: absent
    real(dp) :: y
    y = x
    if (absent) y = ieee_value(1.0_dp, ieee_quiet_nan)
  end function nan_si

end module mc_hysteresis
