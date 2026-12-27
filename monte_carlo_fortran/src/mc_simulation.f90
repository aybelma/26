! ======================================================================
!  mc_simulation : recuit de T_max vers T_min.
!  Chaque echantillon (distribution cationique + graine independantes) est
!  traite par un coeur (OpenMP). Pour un echantillon, tous les champs sont
!  simules ensemble, avec echange de repliques entre champs voisins.
! ======================================================================
module mc_simulation
  use mc_outils
  use mc_reseau,  only: reseau
  use mc_modeles
  implicit none
  private
  public :: mesures, simuler

  ! Grandeurs par echantillon, indices (iT, iH, ech). Unites : energie en K
  ! par formule, chaleur specifique en k_B par formule, aimantation en mu_B.
  type :: mesures
     real(dp), allocatable :: E(:,:,:), C(:,:,:)      ! energie, chaleur specifique
     real(dp), allocatable :: Mabs(:,:,:)             ! <|M|> par formule
     real(dp), allocatable :: Mh(:,:,:)               ! <M//H> par formule
     real(dp), allocatable :: M2(:,:,:)               ! <M**2> par formule**2
     real(dp), allocatable :: U4(:,:,:)               ! cumulant de Binder
     real(dp), allocatable :: ms(:,:,:,:)             ! <|M_a|> par site
     real(dp), allocatable :: ms2(:,:,:,:)            ! <M_a**2> par site**2
     real(dp), allocatable :: chis(:,:,:,:)           ! var(|M_a|)/T par formule
     real(dp), allocatable :: P(:,:,:,:,:)            ! P(a,b) = <M_a.M_b/|M_b|> par formule
     real(dp), allocatable :: E0(:), S0(:)            ! valeurs exactes a T infinie
     real(dp) :: conc(NS_MAX) = 0.0_dp                ! sites par formule
     integer  :: dim = 1                              ! composantes independantes de M
     integer  :: n_formules = 0
  end type mesures

  type :: accumulateur
     real(dp) :: Eref = 0, E = 0, E2 = 0, M = 0, M2 = 0, M4 = 0, Mh = 0
     real(dp) :: ms(NS_MAX) = 0, ms2(NS_MAX) = 0, P(NS_MAX, NS_MAX) = 0
  end type accumulateur

contains

  subroutine simuler(par, res, m, muet)
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res(:)       ! un reseau par echantillon
    type(mesures), intent(out) :: m
    logical, intent(in), optional :: muet    ! .true. : sans suivi a l'ecran
    integer :: ech, nT, nH, ne
    logical :: suivi
    suivi = .true.
    if (present(muet)) suivi = .not. muet
    nT = par%nT; nH = par%nH; ne = par%n_ech
    allocate(m%E(nT,0:nH,ne), m%C(nT,0:nH,ne), m%Mabs(nT,0:nH,ne), m%Mh(nT,0:nH,ne), &
         m%M2(nT,0:nH,ne), m%U4(nT,0:nH,ne), m%ms(NS_MAX,nT,0:nH,ne), &
         m%ms2(NS_MAX,nT,0:nH,ne), m%chis(NS_MAX,nT,0:nH,ne), &
         m%P(NS_MAX,NS_MAX,nT,0:nH,ne), m%E0(ne), m%S0(ne))
    m%conc = real(res(1)%nsite, dp)/res(1)%n_formules
    m%n_formules = res(1)%n_formules
    select case (par%modele)
    case (ISING);      m%dim = 1
    case (POTTS);      m%dim = par%q - 1
    case (XY);         m%dim = 2
    case (HEISENBERG); m%dim = 3
    end select
    do ech = 1, ne
       m%E0(ech) = energie_infinie(par, res(ech))/res(ech)%n_formules
       m%S0(ech) = entropie_infinie(par, res(ech))/res(ech)%n_formules
    end do
    !$omp parallel do schedule(dynamic) default(shared) private(ech)
    do ech = 1, ne
       call recuit(par, res(ech), ech, m, suivi)
    end do
    !$omp end parallel do
  end subroutine simuler

  subroutine recuit(par, res, ech, m, suivi)
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    integer, intent(in) :: ech
    type(mesures), intent(inout) :: m
    logical, intent(in) :: suivi
    type(etat), allocatable :: e(:)
    type(accumulateur), allocatable :: acc(:)
    type(generateur) :: g
    integer, allocatable :: rep(:)
    integer :: it, k, j, h, i, pas
    real(dp) :: x
    logical :: echange

    allocate(e(0:par%nH), acc(0:par%nH), rep(0:par%nH))
    call init_alea(g, par%graine, 2000000 + ech)
    do h = 0, par%nH
       call creer_etat(e(h), par, res, h + (par%nH + 1)*(ech - 1) + 1)
       e(h)%hB = MUB_KB*par%H(h)
       rep(h) = h
    end do
    echange = par%equilibre .and. par%nH > 0
    pas = 0

    do it = par%nT, 1, -1
       do i = 0, par%nH
          e(i)%beta = 1.0_dp/par%T(it)
          e(i)%E = energie_totale(e(i), par, res)
       end do

       do k = 1, par%n_therm
          do i = 0, par%nH
             call balayage(e(i), par, res)
             if (modulo(k, 10) == 0) call regler_pas(e(i))
          end do
          pas = pas + 1
          if (echange) call echanger_champs(e, rep, g, par, res, modulo(pas, 2))
       end do

       do h = 0, par%nH
          acc(h) = accumulateur()
          acc(h)%Eref = e(rep(h))%E
       end do
       do k = 1, par%n_mesure
          do j = 1, par%n_intervalle
             do i = 0, par%nH
                call balayage(e(i), par, res)
             end do
             pas = pas + 1
             if (echange) call echanger_champs(e, rep, g, par, res, modulo(pas, 2))
          end do
          do h = 0, par%nH
             call mesurer(e(rep(h)), par, res, acc(h))
          end do
       end do

       do h = 0, par%nH
          ! controle : energie tenue a jour = energie recalculee
          i = rep(h)
          x = energie_totale(e(i), par, res)
          if (abs(x - e(i)%E) > 1.0e-6_dp*(abs(x) + 1.0_dp)) &
               call arret('derive numerique de l''energie')
          call ranger(par, res, acc(h), it, h, ech, m)
       end do
       if (suivi .and. (modulo(par%nT - it + 1, max(1, par%nT/10)) == 0 .or. it == 1)) then
          !$omp critical
          write(*, '(3x,a,i3,a,f8.2,a,i4,a)') 'echantillon ', ech, ' : T = ', par%T(it), &
               ' K fait (', nint(100.0*(par%nT - it + 1)/par%nT), ' %)'
          flush(6)
          !$omp end critical
       end if
    end do
  end subroutine recuit

  subroutine mesurer(e, par, res, c)
    type(etat), intent(in) :: e
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    type(accumulateur), intent(inout) :: c
    real(dp) :: Mv(e%nc, NS_MAX), Mt(e%nc), x, dE, norme
    integer :: a, b
    dE = e%E - c%Eref
    c%E = c%E + dE; c%E2 = c%E2 + dE*dE
    call aimantations(e, par, res, Mv)
    Mt = sum(Mv, dim=2)
    x = max(produit(e, Mt, Mt), 0.0_dp)
    c%M = c%M + sqrt(x); c%M2 = c%M2 + x; c%M4 = c%M4 + x*x
    c%Mh = c%Mh + composante_h(e, Mt)
    do b = 1, par%ns
       x = max(produit(e, Mv(:, b), Mv(:, b)), 0.0_dp)
       norme = sqrt(x)
       c%ms(b) = c%ms(b) + norme; c%ms2(b) = c%ms2(b) + x
       if (norme <= 0.0_dp) cycle
       do a = 1, par%ns
          c%P(a, b) = c%P(a, b) + produit(e, Mv(:, a), Mv(:, b))/norme
       end do
    end do
  end subroutine mesurer

  subroutine ranger(par, res, c, it, h, ech, m)
    type(parametres), intent(in) :: par
    type(reseau), intent(in) :: res
    type(accumulateur), intent(in) :: c
    integer, intent(in) :: it, h, ech
    type(mesures), intent(inout) :: m
    real(dp) :: nf, T, x, ns(NS_MAX)
    nf = real(res%n_formules, dp); T = par%T(it); x = 1.0_dp/par%n_mesure
    ns = real(max(res%nsite, 1), dp)
    m%E(it, h, ech)    = (c%Eref + c%E*x)/nf
    m%C(it, h, ech)    = (c%E2*x - (c%E*x)**2)/(T*T*nf)
    m%Mabs(it, h, ech) = c%M*x/nf
    m%Mh(it, h, ech)   = c%Mh*x/nf
    m%M2(it, h, ech)   = c%M2*x/nf**2
    m%U4(it, h, ech)   = 0.0_dp
    if (c%M2 > 0.0_dp) m%U4(it, h, ech) = 1.0_dp - c%M4*x/(3.0_dp*(c%M2*x)**2)
    m%ms(:, it, h, ech)   = c%ms*x/ns
    m%ms2(:, it, h, ech)  = c%ms2*x/ns**2
    m%chis(:, it, h, ech) = (c%ms2*x - (c%ms*x)**2)/(T*nf)
    m%P(:, :, it, h, ech) = c%P*x/nf
  end subroutine ranger

end module mc_simulation
