! ======================================================================
!  mc_outils : precision, constantes physiques, types, nombres aleatoires
! ======================================================================
module mc_outils
  use, intrinsic :: iso_fortran_env, only: real64, int64
  implicit none
  public

  integer, parameter :: dp = real64
  integer, parameter :: i8 = int64

  ! --- constantes (CODATA) ---
  real(dp), parameter :: PI      = 3.14159265358979324_dp
  real(dp), parameter :: MEV_EN_K = 11.604518_dp   ! 1 meV = 11.604518 K
  real(dp), parameter :: MUB_KB  = 0.67171382_dp   ! mu_B/k_B       (K/T)
  real(dp), parameter :: R_GAZ   = 8.314462618_dp  ! constante des gaz (J/mol/K)
  real(dp), parameter :: NA_MUB  = 5.5849376_dp    ! N_A*mu_B       (J/T/mol)
  real(dp), parameter :: CHI_CGS = 0.55849376_dp   ! mu_B/T -> emu/(mol.Oe)

  ! --- modeles de spin ---
  integer, parameter :: ISING = 1, POTTS = 2, XY = 3, HEISENBERG = 4

  integer, parameter :: NS_MAX = 4        ! nombre maximal de sites distincts
  integer, parameter :: NTH_MAX = 20      ! nombre maximal de cycles d'hysteresis

  ! --- types de calcul ---
  integer, parameter :: MODE_TEMPERATURE = 1, MODE_DIAGRAMME = 2, MODE_HYSTERESIS = 3

  ! Une espece = un site magnetique distinct (A, B, B', ...)
  type :: espece
     character(len=8) :: nom = '?'
     real(dp) :: S = 0.0_dp      ! spin (0 = non magnetique)
     real(dp) :: g = 2.0_dp      ! facteur de Lande
     real(dp) :: D = 0.0_dp      ! anisotropie uniaxiale (K), D>0 : axe facile
  end type espece

  type :: parametres
     integer  :: modele = ISING
     integer  :: q = 3
     logical  :: ising_multi = .true.   ! Ising : niveaux -S,...,+S (sinon +-S)
     integer  :: nT = 0, nH = 0         ! champs : indices 0..nH
     real(dp), allocatable :: T(:), H(:)
     integer  :: n_therm = 0, n_mesure = 0, n_intervalle = 1, n_ech = 1
     integer  :: graine = 1
     logical  :: equilibre = .true.     ! mouvements collectifs sous champ
     integer  :: ns = 0
     type(espece) :: esp(NS_MAX)
     character(len=16)  :: systeme = ''
     character(len=200) :: dossier = ''
     real(dp) :: theta_D = 0.0_dp       ! temperature de Debye (K), 0 = ignoree
     integer  :: n_atomes = 0           ! atomes par formule
     real(dp) :: masse = 0.0_dp         ! masse molaire (g/mol), 0 = ignoree
     integer  :: mode = MODE_TEMPERATURE
     ! diagramme de phase : parametre balaye et ses valeurs
     character(len=20) :: nom_p = ''
     real(dp), allocatable :: p(:)
     ! cycles d'hysteresis
     integer  :: nTh = 0
     real(dp) :: Th(NTH_MAX) = 0.0_dp   ! temperatures des cycles (K)
     integer  :: nB = 0                 ! points par branche
     real(dp) :: B_max = 0.0_dp         ! champ maximal (T)
     integer  :: n_therm_B = 0, n_mesure_B = 0
  end type parametres

  ! Generateur xoshiro256+ (Blackman & Vigna). Les additions sont faites
  ! modulo 2**62 pour ne jamais provoquer de depassement d'entier signe.
  type :: generateur
     integer(i8) :: s(4) = 0_i8
  end type generateur

contains

  subroutine init_alea(g, graine, flux)
    ! Etat initial construit bit a bit par un generateur de Lehmer.
    type(generateur), intent(out) :: g
    integer, intent(in) :: graine, flux
    integer(i8) :: x, y
    integer :: i, b
    real(dp) :: poubelle
    x = 1_i8 + modulo(int(graine, i8)*7919_i8, 2147483646_i8)
    y = 1_i8 + modulo(int(flux,   i8)*104729_i8 + 12345_i8, 2147483398_i8)
    do i = 1, 50
       x = modulo(48271_i8*x, 2147483647_i8)
       y = modulo(40692_i8*y, 2147483399_i8)
    end do
    do i = 1, 4
       do b = 0, 63
          x = modulo(48271_i8*x, 2147483647_i8)
          y = modulo(40692_i8*y, 2147483399_i8)
          if (modulo(x - y, 2147483647_i8) > 1073741823_i8) g%s(i) = ibset(g%s(i), b)
       end do
    end do
    do i = 1, 1000
       poubelle = alea(g)
    end do
  end subroutine init_alea

  function alea(g) result(u)
    ! Reel uniforme dans [0,1[
    type(generateur), intent(inout) :: g
    real(dp) :: u
    integer(i8) :: r, t
    real(dp), parameter :: ECH = 2.0_dp**(-53)
    r = iand(ishft(g%s(1), -2) + ishft(g%s(4), -2), 4611686018427387903_i8)
    u = real(ishft(r, -9), dp)*ECH
    t = ishft(g%s(2), 17)
    g%s(3) = ieor(g%s(3), g%s(1))
    g%s(4) = ieor(g%s(4), g%s(2))
    g%s(2) = ieor(g%s(2), g%s(3))
    g%s(1) = ieor(g%s(1), g%s(4))
    g%s(3) = ieor(g%s(3), t)
    g%s(4) = ishftc(g%s(4), 45)
  end function alea

  subroutine vecteur_unite(g, v)
    ! Vecteur uniforme sur la sphere unite (Marsaglia)
    type(generateur), intent(inout) :: g
    real(dp), intent(out) :: v(3)
    real(dp) :: a, b, r2, f
    do
       a = 2.0_dp*alea(g) - 1.0_dp
       b = 2.0_dp*alea(g) - 1.0_dp
       r2 = a*a + b*b
       if (r2 < 1.0_dp) exit
    end do
    f = 2.0_dp*sqrt(1.0_dp - r2)
    v = [a*f, b*f, 1.0_dp - 2.0_dp*r2]
  end subroutine vecteur_unite

  subroutine melanger(g, t)
    ! Permutation aleatoire (Fisher-Yates)
    type(generateur), intent(inout) :: g
    integer, intent(inout) :: t(:)
    integer :: i, j, tmp
    do i = size(t), 2, -1
       j = 1 + int(alea(g)*i)
       tmp = t(i); t(i) = t(j); t(j) = tmp
    end do
  end subroutine melanger

  pure subroutine moyenne_erreur(x, m, e)
    ! Moyenne et erreur standard sur les echantillons independants
    real(dp), intent(in)  :: x(:)
    real(dp), intent(out) :: m, e
    integer :: n
    n = size(x)
    m = sum(x)/n
    e = 0.0_dp
    if (n > 1) e = sqrt(sum((x - m)**2)/(real(n - 1, dp)*n))
  end subroutine moyenne_erreur

  subroutine arret(msg)
    character(len=*), intent(in) :: msg
    write(*, '(/,a,/)') ' ERREUR : '//trim(msg)
    stop 1
  end subroutine arret

  pure function minuscule(c) result(m)
    character(len=*), intent(in) :: c
    character(len=len(c)) :: m
    integer :: i, k
    m = c
    do i = 1, len(c)
       k = iachar(c(i:i))
       if (k >= 65 .and. k <= 90) m(i:i) = achar(k + 32)
    end do
  end function minuscule

  pure function texte(x) result(c)
    ! Nombre sans zeros inutiles : "50", "0.25", "-4.5"
    real(dp), intent(in) :: x
    character(len=16) :: c
    integer :: n
    write(c, '(f16.4)') x
    c = adjustl(c)
    n = len_trim(c)
    do while (c(n:n) == '0')
       c(n:n) = ' '; n = n - 1
    end do
    if (c(n:n) == '.') c(n:n) = ' '
    if (c == '-0') c = '0'
  end function texte

  function nom_modele(m) result(n)
    integer, intent(in) :: m
    character(len=10) :: n
    character(len=10), parameter :: noms(4) = &
         [character(len=10) :: 'ising', 'potts', 'xy', 'heisenberg']
    n = noms(m)
  end function nom_modele

  function code_modele(nom) result(m)
    character(len=*), intent(in) :: nom
    integer :: m
    select case (trim(minuscule(adjustl(nom))))
    case ('ising');                 m = ISING
    case ('potts', 'pott', 'pot');  m = POTTS
    case ('xy');                    m = XY
    case ('heisenberg', 'heis', 'heisenberg3d'); m = HEISENBERG
    case default
       m = 0
       call arret("modele inconnu : '"//trim(nom)//"' (ising, potts, xy, heisenberg)")
    end select
  end function code_modele

end module mc_outils
