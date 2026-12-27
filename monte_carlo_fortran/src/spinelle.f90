! ======================================================================
!  SPINELLE  A B B' X4  -  simulation Monte Carlo
!
!  Maille cubique Fd-3m : 8 formules
!    A      : sites tetraedriques 8a
!    B, B'  : sites octaedriques 16d (x_Bp = nombre de B' par formule)
!  Couplages entre premiers voisins : A-A (z=4), A-B (12), B-A (6), B-B (6)
!
!  Usage : ./spinelle [entrees/spinelle.nml] [ising|potts|xy|heisenberg]
! ======================================================================
program spinelle
  use mc_outils
  use mc_entree
  use mc_reseau
  use mc_simulation
  use mc_analyse
  use mc_sorties
  implicit none

  integer, parameter :: A = 1, B = 2, Bp = 3        ! especes
  ! positions en unites a/8
  integer, parameter :: MOTIF_A(3,2) = reshape([0,0,0, 2,2,2], [3,2])
  integer, parameter :: MOTIF_B(3,4) = reshape([5,5,5, 5,7,7, 7,5,7, 7,7,5], [3,4])
  integer, parameter :: CFC(3,4)     = reshape([0,0,0, 0,4,4, 4,0,4, 4,4,0], [3,4])

  type(parametres) :: par
  type(reseau), allocatable :: res(:)
  type(couche) :: couches(3)
  type(mesures) :: m
  type(analyse) :: r
  type(generateur) :: g
  integer :: base(3,24), u, ios, i, k, n, ech, n2
  integer, allocatable :: esp(:), sites(:)
  character(len=200) :: fichier, modele_force, msg

  integer :: L
  real(dp) :: x_Bp, f
  character(len=20) :: ordre_B, unite_J
  character(len=8)  :: nom_A, nom_B, nom_Bp
  real(dp) :: S_A, S_B, S_Bp, g_A, g_B, g_Bp, D_A, D_B, D_Bp
  real(dp) :: J_AA, J_AB, J_ABp, J_BB, J_BBp, J_BpBp
  namelist /materiau/ L, x_Bp, ordre_B, nom_A, nom_B, nom_Bp, S_A, S_B, S_Bp, &
       g_A, g_B, g_Bp, unite_J, J_AA, J_AB, J_ABp, J_BB, J_BBp, J_BpBp, D_A, D_B, D_Bp

  ! ---------------- lecture ----------------
  call arguments('entrees/spinelle.nml', fichier, modele_force)
  open(newunit=u, file=trim(fichier), status='old', action='read', iostat=ios)
  if (ios /= 0) call arret('fichier introuvable : '//trim(fichier))
  L = 6; x_Bp = 1.0_dp; ordre_B = 'aleatoire'; unite_J = 'K'
  nom_A = 'A'; nom_B = 'B'; nom_Bp = 'B'''
  S_A = 0; S_B = 0; S_Bp = 0; g_A = 2; g_B = 2; g_Bp = 2; D_A = 0; D_B = 0; D_Bp = 0
  J_AA = 0; J_AB = 0; J_ABp = 0; J_BB = 0; J_BBp = 0; J_BpBp = 0
  msg = ''
  read(u, nml=materiau, iostat=ios, iomsg=msg)
  call lire_ok(ios, msg, 'materiau')
  par%systeme = 'spinelle'; par%n_atomes = 7; par%ns = 3
  call lire_commun(u, modele_force, par)
  close(u)
  if (L < 2) call arret('L doit etre >= 2')
  if (x_Bp < 0.0_dp .or. x_Bp > 2.0_dp) call arret('x_Bp doit etre entre 0 et 2')

  ! ---------------- especes et couplages (K) ----------------
  f = facteur_unite(unite_J)
  par%esp(A)  = espece(nom_A,  S_A,  g_A,  D_A*f)
  par%esp(B)  = espece(nom_B,  S_B,  g_B,  D_B*f)
  par%esp(Bp) = espece(nom_Bp, S_Bp, g_Bp, D_Bp*f)
  call verifier_especes(par)
  couches(1)%d2 = 11; couches(1)%nom = 'A-O 1ers v.'
  call symetrique(couches(1)%J, A, B,  J_AB*f)
  call symetrique(couches(1)%J, A, Bp, J_ABp*f)
  couches(2)%d2 = 8;  couches(2)%nom = 'O-O 1ers v.'
  call symetrique(couches(2)%J, B,  B,  J_BB*f)
  call symetrique(couches(2)%J, B,  Bp, J_BBp*f)
  call symetrique(couches(2)%J, Bp, Bp, J_BpBp*f)
  couches(3)%d2 = 12; couches(3)%nom = 'A-A 1ers v.'
  call symetrique(couches(3)%J, A, A, J_AA*f)

  ! ---------------- reseau ----------------
  n = 0
  do k = 1, 4
     do i = 1, 2
        n = n + 1; base(:, n) = modulo(MOTIF_A(:, i) + CFC(:, k), 8)
     end do
  end do
  do k = 1, 4
     do i = 1, 4
        n = n + 1; base(:, n) = modulo(MOTIF_B(:, i) + CFC(:, k), 8)
     end do
  end do

  allocate(res(par%n_ech), esp(24*L**3))
  do ech = 1, par%n_ech
     esp = A
     select case (trim(minuscule(adjustl(ordre_B))))
     case ('aleatoire')
        call init_alea(g, par%graine, 1000000 + ech)
        sites = pack([(i, i = 1, size(esp))], [(modulo(i - 1, 24) >= 8, i = 1, size(esp))])
        n2 = nint(x_Bp/2.0_dp*size(sites))
        call occuper(g, sites, n2, B, Bp, esp)
     case ('ordonne')
        ! ordre 1:1 : couches (001) alternees, chaque tetraedre = 2 B + 2 B'
        if (abs(x_Bp - 1.0_dp) > 1.0e-9_dp) call arret("ordre_B='ordonne' exige x_Bp = 1")
        do i = 1, size(esp)
           k = modulo(i - 1, 24) + 1
           if (k > 8) esp(i) = merge(B, Bp, modulo((base(3, k) - 1)/2, 2) == 0)
        end do
     case default
        call arret("ordre_B : 'aleatoire' ou 'ordonne'")
     end select
     call construire_reseau(res(ech), L, base, 8, par%esp, par%ns, esp, couches, 8*L**3)
  end do

  ! ---------------- simulation ----------------
  call preparer_dossier(par)
  write(*, '(/,a,/)') " === Monte Carlo : spinelle A B B' X4 ==="
  call afficher_parametres(6, par, res(1)%N, res(1)%n_formules, &
       real(res(1)%nsite, dp)/res(1)%n_formules)
  write(*, '(a)') '  Coordination moyenne (O = site octaedrique, echantillon 1)'
  call afficher_coordination(res(1), par%esp, par%ns, couches)
  write(*, *)
  call simuler(par, res, m)
  call analyser(par, m, r)
  call ecrire_resultats(par, m, r, res(1)%N, res(1)%n_formules)
  write(*, '(a,/)') ' Fichiers ecrits dans '//trim(par%dossier)//'/ ; figures : cd '// &
       trim(par%dossier)//' && gnuplot tracer.gp'
end program spinelle
