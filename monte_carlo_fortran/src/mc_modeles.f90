! ======================================================================
!  mc_modeles : etat des spins, energie, mises a jour Monte Carlo
!
!  Hamiltonien (chaque paire <ij> est comptee UNE seule fois) :
!   Ising, XY, Heisenberg :
!     H = - som_<ij> J_ij S_i.S_j - som_i D_i (S_i^axe)**2
!         - mu_B B som_i g_i S_i^axe
!   Potts (q etats, convention delta) :
!     H = - som_<ij> J_ij S_i S_j delta(s_i,s_j)
!         - mu_B B som_i g_i S_i (q*delta(s_i,1)-1)/(q-1)
!  J>0 ferromagnetique, J<0 antiferromagnetique.
!  Axe facile et champ : z (Ising, Heisenberg), x (XY), etat 1 (Potts).
!  Algorithmes : bain thermique (Ising, Potts) ; Metropolis adaptatif
!  + sur-relaxation (XY, Heisenberg).
! ======================================================================
module mc_modeles
  use mc_outils
  use mc_reseau, only: reseau
  implicit none
  private
  public :: etat, creer_etat, balayage, regler_pas, energie_totale, &
       energie_infinie, entropie_infinie, aimantations, produit, composante_h, &
       echanger_champs

  integer, parameter :: NIV_MAX = 32

  type :: etat
     type(generateur) :: g
     integer  :: modele = ISING
     integer  :: q = 2
     integer  :: nc = 1                    ! dimension des vecteurs aimantation
     integer  :: axe = 1                   ! composante parallele au champ
     real(dp), allocatable :: s(:,:)       ! spins (nc,N) ; Ising, XY, Heisenberg
     integer,  allocatable :: p(:)         ! etats de Potts (1..q)
     real(dp) :: E = 0.0_dp                ! energie totale (K), tenue a jour
     real(dp) :: hB = 0.0_dp               ! mu_B*B/k_B (K par mu_B)
     real(dp) :: beta = 0.0_dp             ! 1/T
     integer  :: nniv(NS_MAX) = 0          ! Ising : nombre de niveaux
     real(dp) :: niv(NIV_MAX, NS_MAX) = 0.0_dp
     real(dp) :: pas(NS_MAX) = 1.0_dp      ! amplitude des rotations
     real(dp) :: acc(NS_MAX) = 0.0_dp, ess(NS_MAX) = 0.0_dp
     logical  :: locale = .false.          ! .true. : dynamique locale seule (hysteresis)
  end type etat

contains

  subroutine creer_etat(e, par, res, flux)
    ! Configuration initiale aleatoire (T infinie)
    type(etat), intent(out) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    integer, intent(in) :: flux
    integer :: a, i, k
    real(dp) :: v(3), phi, S

    call init_alea(e%g, par%graine, flux)
    e%modele = par%modele
    e%q = par%q
    select case (par%modele)
    case (ISING);      e%nc = 1;     e%axe = 1
    case (XY);         e%nc = 2;     e%axe = 1
    case (HEISENBERG); e%nc = 3;     e%axe = 3
    case (POTTS);      e%nc = par%q; e%axe = 1
    end select

    if (par%modele == ISING) then
       do a = 1, par%ns
          S = par%esp(a)%S
          if (par%ising_multi) then
             e%nniv(a) = nint(2.0_dp*S) + 1
             do k = 1, e%nniv(a)
                e%niv(k, a) = -S + real(k - 1, dp)
             end do
          else
             e%nniv(a) = 2
             e%niv(1:2, a) = [-S, S]
          end if
       end do
    end if

    if (par%modele == POTTS) then
       allocate(e%p(res%N)); e%p = 0
    else
       allocate(e%s(e%nc, res%N)); e%s = 0.0_dp
    end if
    do k = 1, res%n_actifs
       i = res%actif(k); a = res%esp(i); S = par%esp(a)%S
       select case (par%modele)
       case (ISING)
          e%s(1, i) = e%niv(1 + int(alea(e%g)*e%nniv(a)), a)
       case (POTTS)
          e%p(i) = 1 + int(alea(e%g)*par%q)
       case (XY)
          phi = 2.0_dp*PI*alea(e%g)
          e%s(:, i) = S*[cos(phi), sin(phi)]
       case (HEISENBERG)
          call vecteur_unite(e%g, v)
          e%s(:, i) = S*v
       end select
    end do
  end subroutine creer_etat

  ! --------------------------------------------------------------------
  subroutine balayage(e, par, res)
    ! Un pas Monte Carlo par spin (MCS)
    type(etat), intent(inout) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    select case (e%modele)
    case (ISING)
       call bain_ising(e, par, res)
    case (POTTS)
       call bain_potts(e, par, res)
    case (XY)
       call metropolis_xy(e, par, res)
       if (.not. e%locale) call surrelaxation(e, par, res)
    case (HEISENBERG)
       call metropolis_heis(e, par, res)
       if (.not. e%locale) call surrelaxation(e, par, res)
    end select
    if (par%equilibre .and. par%nH > 0 .and. .not. e%locale) call renverser(e, par, res)
  end subroutine balayage

  subroutine bain_ising(e, par, res)
    type(etat), intent(inout) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    integer :: ia, i, k, a, l, n
    real(dp) :: b, D, u, wmax, w(NIV_MAX), cum(NIV_MAX), s0, s1
    do ia = 1, res%n_actifs
       i = res%actif(ia); a = res%esp(i); D = par%esp(a)%D; n = e%nniv(a)
       b = e%hB*par%esp(a)%g
       do k = res%deb(i), res%deb(i+1) - 1
          b = b + res%Jv(k)*e%s(1, res%vois(k))
       end do
       do l = 1, n
          w(l) = e%beta*(b + D*e%niv(l, a))*e%niv(l, a)
       end do
       wmax = maxval(w(1:n))
       u = 0.0_dp
       do l = 1, n
          if (w(l) - wmax > -700.0_dp) u = u + exp(w(l) - wmax)
          cum(l) = u
       end do
       u = u*alea(e%g)
       l = 1
       do while (l < n .and. u >= cum(l))
          l = l + 1
       end do
       s0 = e%s(1, i); s1 = e%niv(l, a)
       e%s(1, i) = s1
       e%E = e%E - b*(s1 - s0) - D*(s1*s1 - s0*s0)
    end do
  end subroutine bain_ising

  subroutine bain_potts(e, par, res)
    type(etat), intent(inout) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    integer :: ia, i, j, k, a, l, l0
    real(dp) :: b(e%q), cum(e%q), u, bmax, x, S
    do ia = 1, res%n_actifs
       i = res%actif(ia); a = res%esp(i); S = par%esp(a)%S
       b = 0.0_dp
       b(1) = e%hB*par%esp(a)%g*real(e%q, dp)/real(e%q - 1, dp)
       do k = res%deb(i), res%deb(i+1) - 1
          j = res%vois(k)
          b(e%p(j)) = b(e%p(j)) + res%Jv(k)*par%esp(res%esp(j))%S
       end do
       bmax = maxval(b)
       u = 0.0_dp
       do l = 1, e%q
          x = e%beta*S*(b(l) - bmax)
          if (x > -700.0_dp) u = u + exp(x)
          cum(l) = u
       end do
       u = u*alea(e%g)
       l = 1
       do while (l < e%q .and. u >= cum(l))
          l = l + 1
       end do
       l0 = e%p(i); e%p(i) = l
       e%E = e%E - S*(b(l) - b(l0))
    end do
  end subroutine bain_potts

  subroutine metropolis_xy(e, par, res)
    type(etat), intent(inout) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    integer :: ia, i, k, a
    real(dp) :: b(2), s0(2), s1(2), dE, phi, D
    logical :: retourne
    do ia = 1, res%n_actifs
       i = res%actif(ia); a = res%esp(i); D = par%esp(a)%D
       b = [e%hB*par%esp(a)%g, 0.0_dp]
       do k = res%deb(i), res%deb(i+1) - 1
          b = b + res%Jv(k)*e%s(1:2, res%vois(k))
       end do
       s0 = e%s(1:2, i)
       retourne = .false.
       if (.not. e%locale) retourne = alea(e%g) < 0.1_dp    ! 10 % de retournements S -> -S
       if (retourne) then
          s1 = -s0
       else
          phi = min(e%pas(a), 1.0_dp)*PI*(2.0_dp*alea(e%g) - 1.0_dp)
          s1 = [s0(1)*cos(phi) - s0(2)*sin(phi), s0(1)*sin(phi) + s0(2)*cos(phi)]
          e%ess(a) = e%ess(a) + 1.0_dp
       end if
       dE = -dot_product(b, s1 - s0) - D*(s1(1)**2 - s0(1)**2)
       if (dE > 0.0_dp) then
          if (alea(e%g) >= exp(-e%beta*dE)) cycle
       end if
       e%s(1:2, i) = s1
       e%E = e%E + dE
       if (.not. retourne) e%acc(a) = e%acc(a) + 1.0_dp
    end do
  end subroutine metropolis_xy

  subroutine metropolis_heis(e, par, res)
    type(etat), intent(inout) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    integer :: ia, i, k, a
    real(dp) :: b(3), s0(3), s1(3), v(3), dE, D, S
    logical :: retourne
    do ia = 1, res%n_actifs
       i = res%actif(ia); a = res%esp(i); D = par%esp(a)%D; S = par%esp(a)%S
       b = [0.0_dp, 0.0_dp, e%hB*par%esp(a)%g]
       do k = res%deb(i), res%deb(i+1) - 1
          b = b + res%Jv(k)*e%s(1:3, res%vois(k))
       end do
       s0 = e%s(1:3, i)
       retourne = .false.
       if (.not. e%locale) retourne = alea(e%g) < 0.1_dp
       if (retourne) then
          s1 = -s0
       else
          call vecteur_unite(e%g, v)
          s1 = s0 + e%pas(a)*S*v
          s1 = s1*(S/sqrt(dot_product(s1, s1)))
          e%ess(a) = e%ess(a) + 1.0_dp
       end if
       dE = -dot_product(b, s1 - s0) - D*(s1(3)**2 - s0(3)**2)
       if (dE > 0.0_dp) then
          if (alea(e%g) >= exp(-e%beta*dE)) cycle
       end if
       e%s(1:3, i) = s1
       e%E = e%E + dE
       if (.not. retourne) e%acc(a) = e%acc(a) + 1.0_dp
    end do
  end subroutine metropolis_heis

  subroutine surrelaxation(e, par, res)
    ! Reflexion du spin par rapport au champ local : energie d'echange et
    ! Zeeman conservees ; l'anisotropie est traitee par un test de Metropolis.
    type(etat), intent(inout) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    integer :: ia, i, k, a, nc, ax
    real(dp) :: b(e%nc), s0(e%nc), s1(e%nc), b2, dE
    nc = e%nc; ax = e%axe
    do ia = 1, res%n_actifs
       i = res%actif(ia); a = res%esp(i)
       b = 0.0_dp; b(ax) = e%hB*par%esp(a)%g
       do k = res%deb(i), res%deb(i+1) - 1
          b = b + res%Jv(k)*e%s(:, res%vois(k))
       end do
       b2 = dot_product(b, b)
       if (b2 < 1.0e-20_dp) cycle
       s0 = e%s(:, i)
       s1 = (2.0_dp*dot_product(s0, b)/b2)*b - s0
       s1 = s1*(par%esp(a)%S/sqrt(dot_product(s1, s1)))
       dE = -par%esp(a)%D*(s1(ax)**2 - s0(ax)**2)
       if (dE > 0.0_dp) then
          if (alea(e%g) >= exp(-e%beta*dE)) cycle
       end if
       e%s(:, i) = s1
       e%E = e%E + dE - dot_product(b, s1 - s0)
    end do
  end subroutine surrelaxation

  subroutine renverser(e, par, res)
    ! Mouvement collectif S -> -S (Potts : echange des etats 1 et k). Il ne
    ! modifie que l'energie Zeeman ; il est propose une fois sur deux.
    type(etat), intent(inout) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    real(dp) :: M(e%nc, NS_MAX), dE
    integer :: ia, i, k
    if (alea(e%g) < 0.5_dp) return
    call aimantations(e, par, res, M)
    k = 1
    if (e%modele == POTTS) then
       k = 2 + int(alea(e%g)*(e%q - 1))
       dE = e%hB*real(e%q, dp)/real(e%q - 1, dp)*(sum(M(1,:)) - sum(M(k,:)))
    else
       dE = 2.0_dp*e%hB*sum(M(e%axe, :))
    end if
    if (dE > 0.0_dp) then
       if (alea(e%g) >= exp(-e%beta*dE)) return
    end if
    if (e%modele == POTTS) then
       do ia = 1, res%n_actifs
          i = res%actif(ia)
          if (e%p(i) == 1) then
             e%p(i) = k
          else if (e%p(i) == k) then
             e%p(i) = 1
          end if
       end do
    else
       e%s = -e%s
    end if
    e%E = e%E + dE
  end subroutine renverser

  subroutine echanger_champs(e, rep, g, par, res, parite)
    ! Echange de repliques entre champs voisins, a meme temperature :
    !   P = min(1, exp(-beta*(h_i - h_j)*(M_i - M_j)))
    ! rep(h) = numero de l'etat simule au champ h. Avec le renversement
    ! global (gratuit a B=0), ce mouvement evite que le systeme reste
    ! bloque dans l'orientation metastable en traversant T_comp sous champ.
    type(etat), intent(inout) :: e(0:)
    integer, intent(inout) :: rep(0:)
    type(generateur), intent(inout) :: g
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    integer, intent(in) :: parite
    integer :: h, i, j
    real(dp) :: Mi, Mj, d, hi, hj
    do h = parite, ubound(rep, 1) - 1, 2
       i = rep(h); j = rep(h+1)
       Mi = aimantation_h(e(i), par, res); Mj = aimantation_h(e(j), par, res)
       hi = e(i)%hB; hj = e(j)%hB
       d = e(i)%beta*(hi - hj)*(Mi - Mj)
       if (d > 0.0_dp) then
          if (alea(g) >= exp(-d)) cycle
       end if
       e(i)%hB = hj; e(i)%E = e(i)%E - (hj - hi)*Mi
       e(j)%hB = hi; e(j)%E = e(j)%E - (hi - hj)*Mj
       rep(h) = j; rep(h+1) = i
    end do
  end subroutine echanger_champs

  function aimantation_h(e, par, res) result(c)
    type(etat), intent(in) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    real(dp) :: c, M(e%nc, NS_MAX)
    call aimantations(e, par, res, M)
    c = composante_h(e, sum(M, dim=2))
  end function aimantation_h

  subroutine regler_pas(e)
    ! Ajuste l'amplitude des rotations vers 50 % d'acceptation.
    ! Appelee uniquement pendant la thermalisation.
    type(etat), intent(inout) :: e
    integer :: a
    do a = 1, NS_MAX
       if (e%ess(a) > 0.0_dp) then
          e%pas(a) = e%pas(a)*min(1.5_dp, max(0.6_dp, 2.0_dp*e%acc(a)/e%ess(a)))
          e%pas(a) = min(10.0_dp, max(1.0e-3_dp, e%pas(a)))
          if (e%modele == XY) e%pas(a) = min(1.0_dp, e%pas(a))
       end if
    end do
    e%acc = 0.0_dp; e%ess = 0.0_dp
  end subroutine regler_pas

  ! --------------------------------------------------------------------
  function energie_totale(e, par, res) result(Et)
    type(etat), intent(in) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    real(dp) :: Et, ech, x, M(e%nc, NS_MAX)
    integer :: ia, i, j, k, a
    Et = 0.0_dp
    do ia = 1, res%n_actifs
       i = res%actif(ia); a = res%esp(i)
       ech = 0.0_dp
       do k = res%deb(i), res%deb(i+1) - 1
          j = res%vois(k)
          if (e%modele == POTTS) then
             if (e%p(i) == e%p(j)) ech = ech + res%Jv(k)*par%esp(a)%S*par%esp(res%esp(j))%S
          else
             ech = ech + res%Jv(k)*dot_product(e%s(:, i), e%s(:, j))
          end if
       end do
       x = 0.0_dp
       if (e%modele /= POTTS) x = par%esp(a)%D*e%s(e%axe, i)**2
       Et = Et - 0.5_dp*ech - x
    end do
    call aimantations(e, par, res, M)
    Et = Et - e%hB*composante_h(e, sum(M, dim=2))
  end function energie_totale

  function energie_infinie(par, res) result(E0)
    ! Energie moyenne exacte a T infinie (K, reseau entier)
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    real(dp) :: E0, s2
    integer :: a
    if (par%modele == POTTS) then
       E0 = -res%SSJ/par%q
       return
    end if
    E0 = 0.0_dp
    do a = 1, par%ns
       s2 = par%esp(a)%S**2
       select case (par%modele)
       case (ISING);      if (par%ising_multi) s2 = par%esp(a)%S*(par%esp(a)%S + 1.0_dp)/3.0_dp
       case (XY);         s2 = s2/2.0_dp
       case (HEISENBERG); s2 = s2/3.0_dp
       end select
       E0 = E0 - res%nsite(a)*par%esp(a)%D*s2
    end do
  end function energie_infinie

  function entropie_infinie(par, res) result(S0)
    ! Entropie a T infinie (unites k_B, reseau entier).
    ! Ising, Potts : comptage exact des etats. XY, Heisenberg : l'entropie
    ! classique n'est definie qu'a une constante pres ; ln(2S+1) sert de
    ! reference conventionnelle.
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    real(dp) :: S0, w
    integer :: a
    S0 = 0.0_dp
    do a = 1, par%ns
       if (par%esp(a)%S <= 0.0_dp) cycle
       w = 2.0_dp*par%esp(a)%S + 1.0_dp
       if (par%modele == POTTS) w = real(par%q, dp)
       if (par%modele == ISING .and. .not. par%ising_multi) w = 2.0_dp
       S0 = S0 + res%nsite(a)*log(w)
    end do
  end function entropie_infinie

  ! --------------------------------------------------------------------
  subroutine aimantations(e, par, res, M)
    ! M(:,a) : aimantation totale du sous-reseau a, en mu_B.
    ! Potts : M(k,a) = som g S sur les sites dans l'etat k.
    type(etat), intent(in) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    real(dp), intent(out) :: M(e%nc, NS_MAX)
    integer :: ia, i, a
    M = 0.0_dp
    if (e%modele == POTTS) then
       do ia = 1, res%n_actifs
          i = res%actif(ia); a = res%esp(i)
          M(e%p(i), a) = M(e%p(i), a) + par%esp(a)%S
       end do
    else
       do ia = 1, res%n_actifs
          i = res%actif(ia); a = res%esp(i)
          M(:, a) = M(:, a) + e%s(:, i)
       end do
    end if
    do a = 1, NS_MAX
       M(:, a) = M(:, a)*par%esp(a)%g
    end do
  end subroutine aimantations

  pure function produit(e, u, v) result(p)
    ! Produit scalaire de deux aimantations. Pour Potts, les q etats sont
    ! les sommets d'un simplexe regulier : e_k.e_l = (q*delta_kl-1)/(q-1).
    type(etat), intent(in) :: e
    real(dp), intent(in) :: u(:), v(:)
    real(dp) :: p
    p = dot_product(u, v)
    if (e%modele == POTTS) p = (e%q*p - sum(u)*sum(v))/real(e%q - 1, dp)
  end function produit

  pure function composante_h(e, u) result(c)
    ! Composante de l'aimantation le long du champ
    type(etat), intent(in) :: e
    real(dp), intent(in) :: u(:)
    real(dp) :: c
    if (e%modele == POTTS) then
       c = (e%q*u(1) - sum(u))/real(e%q - 1, dp)
    else
       c = u(e%axe)
    end if
  end function composante_h

end module mc_modeles
