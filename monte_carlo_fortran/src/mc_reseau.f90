! ======================================================================
!  mc_reseau : positions, listes de voisins et couplages J(i,j)
!  Les distances sont calculees en coordonnees entieres : aucune
!  tolerance numerique n'intervient dans le choix des voisins.
! ======================================================================
module mc_reseau
  use mc_outils
  implicit none
  private
  public :: reseau, couche, construire_reseau, afficher_coordination, symetrique, occuper

  ! Une couche de voisins : distance au carre (unites entieres) et
  ! matrice J(espece i, espece j) en K.
  type :: couche
     integer  :: d2 = 0
     character(len=12) :: nom = ''
     real(dp) :: J(NS_MAX, NS_MAX) = 0.0_dp
  end type couche

  type :: reseau
     integer :: N = 0                      ! nombre total de sites
     integer :: n_formules = 0             ! nombre de formules chimiques
     integer :: n_actifs = 0               ! sites magnetiques (S>0)
     integer,  allocatable :: esp(:)       ! espece de chaque site
     integer,  allocatable :: actif(:)     ! liste des sites magnetiques
     integer,  allocatable :: deb(:)       ! debut de la liste de voisins
     integer,  allocatable :: vois(:)      ! voisins
     real(dp), allocatable :: Jv(:)        ! couplage avec chaque voisin (K)
     integer  :: nsite(NS_MAX) = 0         ! nombre de sites par espece
     real(dp) :: SSJ = 0.0_dp              ! somme des J*Si*Sj sur les paires
     real(dp) :: z(NS_MAX, NS_MAX, 4) = 0.0_dp   ! coordination moyenne
  end type reseau

contains

  subroutine symetrique(J, a, b, val)
    ! J(a,b) = J(b,a) = val
    real(dp), intent(inout) :: J(:,:)
    integer, intent(in) :: a, b
    real(dp), intent(in) :: val
    J(a, b) = val; J(b, a) = val
  end subroutine symetrique

  subroutine occuper(g, sites, n2, e1, e2, esp)
    ! Repartition aleatoire : n2 sites de la liste recoivent l'espece e2,
    ! les autres l'espece e1. La composition est donc exacte.
    type(generateur), intent(inout) :: g
    integer, intent(inout) :: sites(:)
    integer, intent(in) :: n2, e1, e2
    integer, intent(inout) :: esp(:)
    esp(sites) = e1
    call melanger(g, sites)
    esp(sites(1:n2)) = e2
  end subroutine occuper

  subroutine construire_reseau(res, L, base, unite, especes, ns, esp, couches, n_formules)
    ! base(3,nb) : positions de la base en unites entieres ; la maille cubique
    ! mesure "unite". esp(nb*L**3) : espece de chaque site,
    ! numerotation site = nb*(x + L*(y + L*z)) + b.
    type(reseau), intent(out) :: res
    integer, intent(in) :: L, base(:,:), unite, ns, esp(:), n_formules
    type(espece), intent(in) :: especes(:)
    type(couche), intent(in) :: couches(:)
    integer :: nb, a, b, c, i, j, k, x, y, z, dx, dy, dz, d(3), d2, nt, passe, ea, eb
    integer, allocatable :: tr(:,:), ntr(:)
    integer, parameter :: MAXTR = 200

    nb = size(base, 2)
    res%N = nb*L**3
    res%n_formules = n_formules
    allocate(res%esp(res%N), res%deb(res%N + 1))
    res%esp = esp
    do a = 1, ns
       res%nsite(a) = count(esp == a)
    end do

    ! 1) vecteurs de voisinage de chaque site de la base
    allocate(tr(5, nb*MAXTR), ntr(0:nb))
    ntr = 0; nt = 0
    do a = 1, nb
       do b = 1, nb
          do dz = -2, 2; do dy = -2, 2; do dx = -2, 2
             d = base(:,b) + unite*[dx, dy, dz] - base(:,a)
             d2 = sum(d*d)
             if (d2 == 0) cycle
             do c = 1, size(couches)
                if (d2 /= couches(c)%d2) cycle
                nt = nt + 1
                if (nt > size(tr, 2)) call arret('trop de voisins (MAXTR)')
                tr(:, nt) = [b, dx, dy, dz, c]
             end do
          end do; end do; end do
       end do
       ntr(a) = nt
    end do

    ! 2) listes de voisins : 1ere passe = comptage, 2e passe = remplissage
    do passe = 1, 2
       k = 0; i = 0
       do z = 0, L - 1; do y = 0, L - 1; do x = 0, L - 1
          do a = 1, nb
             i = i + 1
             res%deb(i) = k + 1
             ea = esp(i)
             if (especes(ea)%S <= 0.0_dp) cycle
             do nt = ntr(a - 1) + 1, ntr(a)
                j = nb*(modulo(x + tr(2,nt), L) + L*(modulo(y + tr(3,nt), L) &
                     + L*modulo(z + tr(4,nt), L))) + tr(1,nt)
                eb = esp(j); c = tr(5,nt)
                if (passe == 1) res%z(ea, eb, c) = res%z(ea, eb, c) + 1.0_dp
                if (especes(eb)%S <= 0.0_dp) cycle
                if (couches(c)%J(ea, eb) == 0.0_dp) cycle
                k = k + 1
                if (passe == 2) then
                   res%vois(k) = j
                   res%Jv(k)   = couches(c)%J(ea, eb)
                   res%SSJ = res%SSJ + 0.5_dp*res%Jv(k)*especes(ea)%S*especes(eb)%S
                end if
             end do
          end do
       end do; end do; end do
       res%deb(res%N + 1) = k + 1
       if (passe == 1) allocate(res%vois(k), res%Jv(k))
    end do
    do a = 1, ns
       if (res%nsite(a) > 0) res%z(a, :, :) = res%z(a, :, :)/res%nsite(a)
    end do

    ! 3) sites magnetiques
    res%actif = pack([(i, i = 1, res%N)], [(especes(esp(i))%S > 0.0_dp, i = 1, res%N)])
    res%n_actifs = size(res%actif)
    if (res%n_actifs == 0) call arret('aucun site magnetique (tous les S sont nuls)')
  end subroutine construire_reseau

  subroutine afficher_coordination(res, especes, ns, couches)
    type(reseau), intent(in) :: res
    type(espece), intent(in) :: especes(:)
    integer, intent(in) :: ns
    type(couche), intent(in) :: couches(:)
    integer :: a, b, c
    write(*, '(a)') '   paire         couche        <z>      J (K)   (J non nuls)'
    do c = 1, size(couches)
       do a = 1, ns
          if (especes(a)%S <= 0.0_dp .or. res%nsite(a) == 0) cycle
          do b = 1, ns
             if (especes(b)%S <= 0.0_dp .or. res%z(a, b, c) == 0.0_dp) cycle
             if (couches(c)%J(a, b) == 0.0_dp) cycle
             write(*, '(3x,a,1x,a,1x,a,t18,a,t30,f7.3,f11.3)') trim(especes(a)%nom), '->', &
                  trim(especes(b)%nom), couches(c)%nom, res%z(a, b, c), couches(c)%J(a, b)
          end do
       end do
    end do
  end subroutine afficher_coordination

end module mc_reseau
