! ======================================================================
!  mc_analyse : entropie, enthalpie, effet magnetocalorique, T_c, T_comp
! ======================================================================
module mc_analyse
  use mc_outils
  use mc_simulation, only: mesures
  implicit none
  private
  public :: courbe, analyse, pic_mc, analyser, NC_MAX

  integer, parameter :: NC_MAX = 8        ! nombre maximal de T_comp

  type :: courbe                          ! moyenne et erreur (iT, iH)
     real(dp), allocatable :: v(:,:), e(:,:)
  end type courbe

  type :: pic_mc                          ! pic magnetocalorique
     real(dp) :: y = 0.0_dp, T = 0.0_dp, RCP = 0.0_dp, RC = 0.0_dp, T1 = 0.0_dp, T2 = 0.0_dp
     logical  :: ok = .false.
  end type pic_mc

  type :: analyse
     type(courbe) :: Mabs, Msg, Mh, U4            ! aimantation
     type(courbe) :: chi, chi_para                ! susceptibilite
     type(courbe) :: E, C, S, dH                  ! J/mol, J/(mol.K)
     type(courbe) :: dSmax, dSdir, dTad           ! magnetocalorique
     type(courbe) :: ms(NS_MAX), msg_s(NS_MAX), chis(NS_MAX)
     integer  :: ref = 1                          ! sous-reseau de reference
     real(dp) :: M_sat = 0.0_dp                   ! moment total colineaire T=0
     logical  :: Tc_C_ok = .false., Tc_chi_ok = .false.
     real(dp) :: Tc_C = 0.0_dp, Tc_chi = 0.0_dp
     real(dp) :: eTc_C = 0.0_dp, eTc_chi = 0.0_dp ! erreur standard sur les echantillons
     integer  :: n_comp = 0
     real(dp) :: T_comp(NC_MAX) = 0.0_dp, e_comp(NC_MAX) = 0.0_dp
     type(pic_mc), allocatable :: pic(:)          ! maximum global de -dS_M
     type(pic_mc), allocatable :: pic_Tc(:)       ! maximum au voisinage de T_c
     real(dp) :: S_inf = 0.0_dp                   ! J/(mol.K)
     real(dp) :: ecart = 0.0_dp                   ! ecart quadratique Maxwell/directe
     real(dp) :: f_masse = 1.0_dp                 ! J/(mol.K) -> J/(kg.K)
  end type analyse

contains

  subroutine analyser(par, m, r)
    type(parametres), intent(in) :: par
    type(mesures), intent(in) :: m
    type(analyse), intent(out) :: r
    integer :: nT, nH, ne, it, h, k, a
    real(dp), allocatable :: S(:,:,:), x(:,:,:), dM(:,:,:), Mp(:,:,:)
    real(dp) :: num, den, poids(NS_MAX)

    nT = par%nT; nH = par%nH; ne = par%n_ech
    allocate(S(nT,0:nH,ne), x(nT,0:nH,ne), dM(nT,0:nH,ne), Mp(nT,0:nH,ne))
    r%S_inf = R_GAZ*sum(m%S0)/ne
    if (par%masse > 0.0_dp) r%f_masse = 1000.0_dp/par%masse

    ! --- sous-reseau de reference : le mieux ordonne en moyenne sur T ---
    poids = -1.0_dp
    do a = 1, par%ns
       den = par%esp(a)%g*par%esp(a)%S
       if (den > 0.0_dp .and. m%conc(a) > 0.0_dp) poids(a) = sum(m%ms2(a, :, 0, :))/den**2
    end do
    r%ref = maxloc(poids, dim=1)

    ! --- aimantations signees : projection, mesure par mesure, sur la
    !     direction instantanee du sous-reseau de reference r :
    !     m_a = <M_a.M_r/|M_r|>
    do a = 1, par%ns
       x(:, 0:, :) = m%P(a, r%ref, :, :, :)
       if (m%conc(a) > 0.0_dp) x = x/m%conc(a)
       call resumer(x, r%msg_s(a))
       call resumer(m%ms(a, :, :, :), r%ms(a))
       call resumer(m%chis(a, :, :, :)*MUB_KB*CHI_CGS, r%chis(a))
    end do
    Mp(:, 0:, :) = sum(m%P(1:par%ns, r%ref, :, :, :), dim=1)
    call resumer(Mp,     r%Msg)
    call resumer(m%Mabs, r%Mabs)
    call resumer(m%Mh,   r%Mh)
    call resumer(m%U4,   r%U4)
    ! chi = (<M**2> - <M.M_r/|M_r|>**2)/T. Avec <|M|> a la place de la
    ! projection, chi presenterait un creux artificiel a T_comp.
    ! chi_para = <M**2>/(d T) : valeur exacte pour B = 0 et T > T_c.
    do it = 1, nT
       x(it, :, :) = m%n_formules*(m%M2(it, :, :) - Mp(it, :, :)**2)/par%T(it)*MUB_KB*CHI_CGS
    end do
    call resumer(x, r%chi)
    do it = 1, nT
       x(it, :, :) = m%n_formules*m%M2(it, :, :)/(m%dim*par%T(it))*MUB_KB*CHI_CGS
    end do
    call resumer(x, r%chi_para)
    r%M_sat = 0.0_dp
    do a = 1, par%ns
       r%M_sat = r%M_sat + m%conc(a)*par%esp(a)%g*par%esp(a)%S
    end do

    ! --- energie, chaleur specifique, enthalpie, entropie ---
    call resumer(m%E*R_GAZ, r%E)
    call resumer(m%C*R_GAZ, r%C)
    do it = 1, nT
       x(it, :, :) = (m%E(it, :, :) - m%E(1, :, :))*R_GAZ
    end do
    call resumer(x, r%dH)
    ! Entropie par integration depuis T infinie :
    !   T > T_max : E(beta) quadratique, fixee par E(0), E(beta_max), C(T_max)
    !   ailleurs  : S(T1) = S(T2) - int C/T dT, C(T) quadratique par segment
    !               et contrainte par la difference d'energie E(T2) - E(T1)
    do k = 1, ne
       do h = 0, nH
          S(nT, h, k) = m%S0(k) + (m%E(nT, h, k) - m%E0(k))/(3.0_dp*par%T(nT)) &
               - m%C(nT, h, k)/6.0_dp
          do it = nT - 1, 1, -1
             S(it, h, k) = S(it+1, h, k) - delta_S(par%T(it), par%T(it+1), &
                  m%E(it, h, k), m%E(it+1, h, k), m%C(it, h, k), m%C(it+1, h, k))
          end do
       end do
    end do
    S = S*R_GAZ
    call resumer(S, r%S)

    ! --- effet magnetocalorique : -Delta S_M(T, 0 -> B) ---
    do h = 0, nH
       x(:, h, :) = -(S(:, h, :) - S(:, 0, :))
    end do
    call resumer(x, r%dSdir)
    ! relation de Maxwell. A B=0, la limite B->0+ de M est l'aimantation
    ! spontanee |<M.M_r/|M_r|>|.
    dM(:, 0:, :) = m%Mh
    dM(:, 0, :) = abs(Mp(:, 0, :))
    x(:, 0, :) = 0.0_dp
    do k = 1, ne
       do h = 0, nH
          S(:, h, k) = derivee(par%T, dM(:, h, k))
       end do
       do h = 1, nH
          x(:, h, k) = x(:, h-1, k) - 0.5_dp*(par%H(h) - par%H(h-1)) &
               *(S(:, h, k) + S(:, h-1, k))*NA_MUB
       end do
    end do
    call resumer(x, r%dSmax)
    ! variation adiabatique de temperature : S_tot(T+dT, B) = S_tot(T, 0),
    ! S_tot = S_mag + S_reseau (Debye)
    r%dTad = r%dSmax
    do h = 0, nH
       call isentrope(par%T, r%S%v(:, 0) + [(s_debye(par%T(it), par%theta_D, par%n_atomes), &
            it = 1, nT)], r%dSmax%v(:, h), r%dSmax%e(:, h), r%dTad%v(:, h), r%dTad%e(:, h))
    end do
    r%ecart = 0.0_dp
    if (nH > 0) r%ecart = sqrt(sum((r%dSmax%v(:, nH) - r%dSdir%v(:, nH))**2)/nT)

    ! --- temperatures caracteristiques a B = 0 ---
    call maximum_courbe(par%T, r%C%v(:, 0), r%Tc_C, r%Tc_C_ok)
    call maximum_courbe(par%T, r%chis(r%ref)%v(:, 0), r%Tc_chi, r%Tc_chi_ok)
    r%eTc_C   = erreur_Tc(par%T, m%C(:, 0, :))
    r%eTc_chi = erreur_Tc(par%T, m%chis(r%ref, :, 0, :))
    num = par%T(nT)
    if (r%Tc_chi_ok) num = r%Tc_chi
    call compensation(par%T, r%Msg%v(:, 0), r%Msg%e(:, 0), num, 0.005_dp*r%M_sat, &
         r%n_comp, r%T_comp, r%e_comp)

    ! --- pics magnetocaloriques : maximum global et maximum pres de T_c ---
    allocate(r%pic(nH), r%pic_Tc(nH))
    do h = 1, nH
       r%pic(h) = refroidissement(par%T, r%dSmax%v(:, h), maxloc(r%dSmax%v(:, h), dim=1))
       if (.not. r%Tc_chi_ok) cycle
       k = maxloc(r%dSmax%v(:, h), dim=1, &
            mask=par%T > 0.85_dp*r%Tc_chi .and. par%T < 1.15_dp*r%Tc_chi)
       if (k > 0) r%pic_Tc(h) = refroidissement(par%T, r%dSmax%v(:, h), k)
    end do
  end subroutine analyser

  function erreur_Tc(T, y) result(e)
    ! Dispersion de la position du pic d'un echantillon a l'autre
    real(dp), intent(in) :: T(:), y(:,:)
    real(dp) :: e, moy, Tm(size(y, 2))
    integer :: k
    logical :: ok
    do k = 1, size(y, 2)
       call maximum_courbe(T, y(:, k), Tm(k), ok)
    end do
    call moyenne_erreur(Tm, moy, e)
  end function erreur_Tc

  subroutine resumer(x, c)
    real(dp), intent(in) :: x(:, 0:, :)
    type(courbe), intent(out) :: c
    integer :: i, h
    allocate(c%v(size(x, 1), 0:ubound(x, 2)), c%e(size(x, 1), 0:ubound(x, 2)))
    do h = 0, ubound(x, 2)
       do i = 1, size(x, 1)
          call moyenne_erreur(x(i, h, :), c%v(i, h), c%e(i, h))
       end do
    end do
  end subroutine resumer

  pure function derivee(x, y) result(d)
    ! Derivee centree sur grille non uniforme (decentree aux extremites)
    real(dp), intent(in) :: x(:), y(:)
    real(dp) :: d(size(x)), h1, h2
    integer :: i, n
    n = size(x)
    d(1) = (y(2) - y(1))/(x(2) - x(1))
    d(n) = (y(n) - y(n-1))/(x(n) - x(n-1))
    do i = 2, n - 1
       h1 = x(i) - x(i-1); h2 = x(i+1) - x(i)
       d(i) = (h1*h1*y(i+1) + (h2*h2 - h1*h1)*y(i) - h2*h2*y(i-1))/(h1*h2*(h1 + h2))
    end do
  end function derivee

  pure function delta_S(T1, T2, E1, E2, C1, C2) result(dS)
    ! int_{T1}^{T2} C/T dT (Gauss-Legendre, 5 points)
    real(dp), intent(in) :: T1, T2, E1, E2, C1, C2
    real(dp) :: dS, h, k, u
    real(dp), parameter :: X(5) = [-0.9061798459386640_dp, -0.5384693101056831_dp, 0.0_dp, &
         0.5384693101056831_dp, 0.9061798459386640_dp]
    real(dp), parameter :: W(5) = [0.2369268850561891_dp, 0.4786286704993665_dp, &
         0.5688888888888889_dp, 0.4786286704993665_dp, 0.2369268850561891_dp]
    integer :: i
    h = T2 - T1
    k = (E2 - E1)/h - 0.5_dp*(C1 + C2)
    dS = 0.0_dp
    do i = 1, 5
       u = 0.5_dp*(1.0_dp + X(i))
       dS = dS + 0.5_dp*W(i)*h*(C1 + (C2 - C1)*u + 6.0_dp*k*u*(1.0_dp - u))/(T1 + h*u)
    end do
  end function delta_S

  pure function s_debye(T, theta, n) result(s)
    ! Entropie de reseau (Debye), J/(mol.K)
    real(dp), intent(in) :: T, theta
    integer, intent(in) :: n
    real(dp) :: s, xm, dx, x, som
    integer :: i
    integer, parameter :: NP = 400
    s = 0.0_dp
    if (theta <= 0.0_dp .or. n <= 0) return
    xm = theta/T; dx = min(xm, 60.0_dp)/NP; som = 0.0_dp
    do i = 1, NP                                 ! Simpson, int x**3/(e**x - 1)
       x = i*dx
       som = som + x**3*exp(-x)/(1.0_dp - exp(-x))*merge(1.0_dp, &
            merge(4.0_dp, 2.0_dp, modulo(i, 2) == 1), i == NP)
    end do
    s = 3.0_dp*n*R_GAZ*(4.0_dp*som*dx/3.0_dp/xm**3 - log(1.0_dp - exp(-xm)))
  end function s_debye

  pure subroutine isentrope(T, S0, y, ey, dT, edT)
    ! Resout SB(T+dT) = S0(T) avec SB = S0 - y. Les points dont la solution
    ! sort de la plage de temperature recoivent NaN (non traces).
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    real(dp), intent(in)  :: T(:), S0(:), y(:), ey(:)
    real(dp), intent(out) :: dT(:), edT(:)
    real(dp) :: SB(size(T)), pente
    integer :: i, j, n
    n = size(T); SB = S0 - y
    do i = 1, n
       if (SB(i) <= S0(i)) then                  ! rechauffement : vers le haut
          j = i
          do while (j < n - 1)
             if (SB(j+1) >= S0(i)) exit
             j = j + 1
          end do
       else                                      ! refroidissement : vers le bas
          j = i - 1
          do while (j > 1)
             if (SB(j) <= S0(i)) exit
             j = j - 1
          end do
       end if
       j = max(1, min(j, n - 1))
       pente = (SB(j+1) - SB(j))/(T(j+1) - T(j))
       if ((SB(j) - S0(i))*(SB(j+1) - S0(i)) > 0.0_dp .or. pente <= 0.0_dp) then
          dT(i)  = ieee_value(1.0_dp, ieee_quiet_nan)
          edT(i) = dT(i)
       else
          dT(i)  = T(j) + (S0(i) - SB(j))/pente - T(i)
          edT(i) = ey(i)/pente
       end if
    end do
  end subroutine isentrope

  pure subroutine maximum_courbe(T, y, Tm, ok)
    ! Maximum interieur, affine par une parabole sur trois points
    real(dp), intent(in) :: T(:), y(:)
    real(dp), intent(out) :: Tm
    logical, intent(out) :: ok
    integer :: i
    real(dp) :: a, b, h1, h2
    i = maxloc(y, dim=1)
    Tm = T(i)
    ok = i > 1 .and. i < size(T)
    if (.not. ok) return
    h1 = T(i) - T(i-1); h2 = T(i+1) - T(i)
    a = (y(i+1) - y(i))/h2 - (y(i) - y(i-1))/h1      ! courbure (<0)
    b = ((y(i+1) - y(i))*h1/h2 + (y(i) - y(i-1))*h2/h1)
    if (a < 0.0_dp) Tm = T(i) - 0.5_dp*b/a
    Tm = min(max(Tm, T(i-1)), T(i+1))
  end subroutine maximum_courbe

  pure subroutine compensation(T, M, eM, Tc, seuil, n, Tcp, eTcp)
    ! T_comp : changement de signe de l'aimantation signee en dessous de Tc.
    ! Un croisement n'est retenu que si |M| depasse le seuil et 3 erreurs
    ! de chaque cote, ce qui elimine le bruit autour de zero.
    real(dp), intent(in) :: T(:), M(:), eM(:), Tc, seuil
    integer, intent(out) :: n
    real(dp), intent(out) :: Tcp(:), eTcp(:)
    integer :: i, k, sgn, s
    real(dp) :: pente
    n = 0; Tcp = 0.0_dp; eTcp = 0.0_dp; sgn = 0
    do i = 1, size(T)
       if (T(i) >= Tc) exit
       if (abs(M(i)) < max(seuil, 3.0_dp*eM(i))) cycle
       s = merge(1, -1, M(i) > 0.0_dp)
       if (sgn /= 0 .and. s /= sgn .and. n < size(Tcp)) then
          k = i                               ! dernier croisement avant i
          do while (M(k-1)*M(i) > 0.0_dp)
             k = k - 1
          end do
          n = n + 1
          pente = (M(k) - M(k-1))/(T(k) - T(k-1))
          Tcp(n) = T(k-1) - M(k-1)/pente
          eTcp(n) = 0.5_dp*(eM(k) + eM(k-1))/abs(pente)
       end if
       sgn = s
    end do
  end subroutine compensation

  pure function refroidissement(T, y, k) result(p)
    ! Pic d'indice k : RCP = hauteur * largeur a mi-hauteur (T1 a T2) ;
    ! RC = aire sous la courbe entre T1 et T2
    real(dp), intent(in) :: T(:), y(:)
    integer, intent(in) :: k
    type(pic_mc) :: p
    integer :: i, j, l, n
    real(dp) :: dm
    n = size(T)
    p%y = y(k); p%T = T(k)
    if (p%y <= 0.0_dp) return
    dm = 0.5_dp*p%y
    i = k
    do while (i > 1)
       if (y(i) < dm) exit
       i = i - 1
    end do
    j = k
    do while (j < n)
       if (y(j) < dm) exit
       j = j + 1
    end do
    if (y(i) >= dm .or. y(j) >= dm) return        ! largeur hors de la plage de T
    p%T1 = T(i) + (dm - y(i))/(y(i+1) - y(i))*(T(i+1) - T(i))
    p%T2 = T(j-1) + (dm - y(j-1))/(y(j) - y(j-1))*(T(j) - T(j-1))
    p%RCP = p%y*(p%T2 - p%T1)
    p%RC = 0.5_dp*(dm + y(i+1))*(T(i+1) - p%T1) + 0.5_dp*(dm + y(j-1))*(p%T2 - T(j-1))
    do l = i + 1, j - 2
       p%RC = p%RC + 0.5_dp*(y(l) + y(l+1))*(T(l+1) - T(l))
    end do
    p%ok = .true.
  end function refroidissement

end module mc_analyse
