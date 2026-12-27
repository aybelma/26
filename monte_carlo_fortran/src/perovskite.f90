! ======================================================================
!  PEROVSKITE  A(1-x) A'(x) B(1-y) B'(y) X3  -  simulation Monte Carlo
!
!  Maille cubique Pm-3m : 1 formule
!    A, A'  : sites 1a (0,0,0)          x_Ap = fraction de A'
!    B, B'  : sites 1b (1/2,1/2,1/2)    x_Bp = fraction de B'
!  Couplages : B-B 1ers voisins (z=6), A-A (z=6), A-B (z=8),
!              B-B 2es voisins (z=12, J2_*)
!  Double perovskite A2BB'X6 : x_Bp = 0.5 et ordre_B = 'damier'
!
!  Usage : ./perovskite [entrees/perovskite.nml] [modele] [calcul]
!    modele : ising, potts, xy, heisenberg
!    calcul : temperature, diagramme, hysteresis
! ======================================================================
module structure_perovskite
  use mc_outils
  use mc_entree, only: lire_ok, facteur_unite
  use mc_reseau
  implicit none
  private
  public :: construire

  integer, parameter :: A = 1, Ap = 2, B = 3, Bp = 4   ! especes
  ! positions en unites a/2
  integer, parameter :: BASE(3,2) = reshape([0,0,0, 1,1,1], [3,2])

contains

  subroutine construire(fichier, surcharge, par, res, couches)
    ! Lit &materiau, applique la surcharge eventuelle ("J_AB = -20"), puis
    ! construit les especes, les couplages et un reseau par echantillon.
    character(len=*), intent(in) :: fichier, surcharge
    type(parametres), intent(inout) :: par
    type(reseau), allocatable, intent(out) :: res(:)
    type(couche), allocatable, intent(out) :: couches(:)
    type(generateur) :: g
    integer :: u, ios, ech
    integer, allocatable :: esp(:)
    character(len=200) :: msg, ligne

    integer :: L
    real(dp) :: x_Ap, x_Bp, f
    character(len=20) :: ordre_A, ordre_B, unite_J
    character(len=8)  :: nom_A, nom_Ap, nom_B, nom_Bp
    real(dp) :: S_A, S_Ap, S_B, S_Bp, g_A, g_Ap, g_B, g_Bp, D_A, D_Ap, D_B, D_Bp
    real(dp) :: J_AA, J_AAp, J_ApAp, J_AB, J_ABp, J_ApB, J_ApBp, J_BB, J_BBp, J_BpBp
    real(dp) :: J2_BB, J2_BBp, J2_BpBp
    namelist /materiau/ L, x_Ap, x_Bp, ordre_A, ordre_B, nom_A, nom_Ap, nom_B, nom_Bp, &
         S_A, S_Ap, S_B, S_Bp, g_A, g_Ap, g_B, g_Bp, unite_J, &
         J_AA, J_AAp, J_ApAp, J_AB, J_ABp, J_ApB, J_ApBp, J_BB, J_BBp, J_BpBp, &
         J2_BB, J2_BBp, J2_BpBp, D_A, D_Ap, D_B, D_Bp


    ! ---------------- lecture ----------------
    L = 10; x_Ap = 0; x_Bp = 0; ordre_A = 'aleatoire'; ordre_B = 'aleatoire'; unite_J = 'K'
    nom_A = 'A'; nom_Ap = 'A'''; nom_B = 'B'; nom_Bp = 'B'''
    S_A = 0; S_Ap = 0; S_B = 0; S_Bp = 0; g_A = 2; g_Ap = 2; g_B = 2; g_Bp = 2
    D_A = 0; D_Ap = 0; D_B = 0; D_Bp = 0
    J_AA = 0; J_AAp = 0; J_ApAp = 0; J_AB = 0; J_ABp = 0; J_ApB = 0; J_ApBp = 0
    J_BB = 0; J_BBp = 0; J_BpBp = 0; J2_BB = 0; J2_BBp = 0; J2_BpBp = 0
    msg = ''
    open(newunit=u, file=trim(fichier), status='old', action='read', iostat=ios)
    if (ios /= 0) call arret('fichier introuvable : '//trim(fichier))
    read(u, nml=materiau, iostat=ios, iomsg=msg)
    call lire_ok(ios, msg, 'materiau')
    close(u)
    if (len_trim(surcharge) > 0) then
       ligne = '&materiau '//trim(surcharge)//' /'
       read(ligne, nml=materiau, iostat=ios, iomsg=msg)
       if (ios /= 0) call arret('parametre du diagramme refuse ('//trim(surcharge)//') : '//trim(msg))
    end if
    par%ns = 4
    if (L < 3) call arret('L doit etre >= 3')
    if (min(x_Ap, x_Bp) < 0.0_dp .or. max(x_Ap, x_Bp) > 1.0_dp) &
         call arret('x_Ap et x_Bp doivent etre entre 0 et 1')

    ! ---------------- especes et couplages (K) ----------------
    f = facteur_unite(unite_J)
    par%esp(A)  = espece(nom_A,  S_A,  g_A,  D_A*f)
    par%esp(Ap) = espece(nom_Ap, S_Ap, g_Ap, D_Ap*f)
    par%esp(B)  = espece(nom_B,  S_B,  g_B,  D_B*f)
    par%esp(Bp) = espece(nom_Bp, S_Bp, g_Bp, D_Bp*f)
    allocate(couches(3))
    couches(1)%d2 = 4; couches(1)%nom = '1ers v. (a)'
    call symetrique(couches(1)%J, B,  B,  J_BB*f)
    call symetrique(couches(1)%J, B,  Bp, J_BBp*f)
    call symetrique(couches(1)%J, Bp, Bp, J_BpBp*f)
    call symetrique(couches(1)%J, A,  A,  J_AA*f)
    call symetrique(couches(1)%J, A,  Ap, J_AAp*f)
    call symetrique(couches(1)%J, Ap, Ap, J_ApAp*f)
    couches(2)%d2 = 3; couches(2)%nom = 'A-B 1ers v.'
    call symetrique(couches(2)%J, A,  B,  J_AB*f)
    call symetrique(couches(2)%J, A,  Bp, J_ABp*f)
    call symetrique(couches(2)%J, Ap, B,  J_ApB*f)
    call symetrique(couches(2)%J, Ap, Bp, J_ApBp*f)
    couches(3)%d2 = 8; couches(3)%nom = 'B-B 2es v.'
    call symetrique(couches(3)%J, B,  B,  J2_BB*f)
    call symetrique(couches(3)%J, B,  Bp, J2_BBp*f)
    call symetrique(couches(3)%J, Bp, Bp, J2_BpBp*f)

    ! ---------------- reseau ----------------
    allocate(res(par%n_ech), esp(2*L**3))
    do ech = 1, par%n_ech
       call init_alea(g, par%graine, 1000000 + ech)
       call repartir(1, x_Ap, ordre_A, 'ordre_A', A, Ap)
       call repartir(2, x_Bp, ordre_B, 'ordre_B', B, Bp)
       call construire_reseau(res(ech), L, BASE, 2, par%esp, par%ns, esp, couches, L**3)
    end do

  contains

    subroutine repartir(ib, x, ordre, nom, e1, e2)
      ! Occupation du sous-reseau ib (1 = A, 2 = B) par les especes e1 et e2
      integer, intent(in) :: ib, e1, e2
      real(dp), intent(in) :: x
      character(len=*), intent(in) :: ordre, nom
      integer :: ix, iy, iz, i, k
      integer, allocatable :: sites(:)
      logical :: ordonne
      ordonne = .false.
      select case (trim(minuscule(adjustl(ordre))))
      case ('aleatoire')
         sites = [(2*(i - 1) + ib, i = 1, L**3)]
         call occuper(g, sites, nint(x*L**3), e1, e2, esp)
         return
      case ('damier', 'couches')
         ordonne = .true.
      end select
      if (.not. ordonne) call arret(nom//" : 'aleatoire', 'damier' ou 'couches'")
      if (abs(x - 0.5_dp) > 1.0e-9_dp .or. modulo(L, 2) /= 0) &
           call arret(nom//' = '//trim(ordre)//' exige une fraction 0.5 et L pair')
      do iz = 0, L - 1
         do iy = 0, L - 1
            do ix = 0, L - 1
               k = ix + iy + iz
               if (trim(minuscule(adjustl(ordre))) == 'couches') k = iz
               i = 2*(ix + L*(iy + L*iz)) + ib
               esp(i) = merge(e1, e2, modulo(k, 2) == 0)
            end do
         end do
      end do
    end subroutine repartir


  end subroutine construire

end module structure_perovskite

! ======================================================================
program perovskite
  use mc_pilote, only: executer
  use structure_perovskite, only: construire
  implicit none
  call executer("perovskite A A' B B' X3", 'perovskite', 5, construire)
end program perovskite
