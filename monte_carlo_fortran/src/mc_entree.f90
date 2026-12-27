! ======================================================================
!  mc_entree : lecture des groupes namelist communs aux deux programmes
! ======================================================================
module mc_entree
  use mc_outils
  implicit none
  private
  public :: arguments, lire_commun, lire_ok, verifier_especes, facteur_unite

contains

  subroutine arguments(defaut, fichier, modele_force)
    ! Usage : programme [fichier.nml] [modele]
    character(len=*), intent(in)  :: defaut
    character(len=*), intent(out) :: fichier, modele_force
    fichier = defaut; modele_force = ''
    if (command_argument_count() >= 1) call get_command_argument(1, fichier)
    if (command_argument_count() >= 2) call get_command_argument(2, modele_force)
  end subroutine arguments

  subroutine lire_ok(ios, msg, groupe)
    integer, intent(in) :: ios
    character(len=*), intent(in) :: msg, groupe
    if (ios /= 0) call arret('groupe &'//groupe//' : '//trim(msg))
  end subroutine lire_ok

  function facteur_unite(unite) result(f)
    character(len=*), intent(in) :: unite
    real(dp) :: f
    select case (trim(minuscule(adjustl(unite))))
    case ('k');   f = 1.0_dp
    case ('mev'); f = MEV_EN_K
    case default
       f = 0.0_dp
       call arret("unite_J doit etre 'K' ou 'meV'")
    end select
  end function facteur_unite

  subroutine lire_commun(u, modele_force, par)
    ! par%systeme doit etre defini avant l'appel
    integer, intent(in) :: u
    character(len=*), intent(in) :: modele_force
    type(parametres), intent(inout) :: par
    character(len=20)  :: modele
    character(len=200) :: dossier, msg
    integer  :: q_potts, n_T, n_H, n_therm, n_mesure, n_intervalle, n_ech, graine
    integer  :: n_atomes, ios, i
    logical  :: ising_multi, equilibre
    real(dp) :: T_min, T_max, H_max, theta_D, masse_molaire
    namelist /spins/ modele, q_potts, ising_multi
    namelist /simulation/ T_min, T_max, n_T, H_max, n_H, n_therm, n_mesure, &
         n_intervalle, n_ech, graine, equilibre
    namelist /sorties/ dossier, theta_D, n_atomes, masse_molaire

    modele = 'ising'; q_potts = 3; ising_multi = .true.
    T_min = 10.0_dp; T_max = 600.0_dp; n_T = 60; H_max = 5.0_dp; n_H = 5
    n_therm = 1000; n_mesure = 3000; n_intervalle = 1; n_ech = 4; graine = 12345
    equilibre = .true.
    dossier = ''; theta_D = 0.0_dp; masse_molaire = 0.0_dp; n_atomes = par%n_atomes

    msg = ''
    rewind(u); read(u, nml=spins, iostat=ios, iomsg=msg);      call lire_ok(ios, msg, 'spins')
    rewind(u); read(u, nml=simulation, iostat=ios, iomsg=msg); call lire_ok(ios, msg, 'simulation')
    rewind(u); read(u, nml=sorties, iostat=ios, iomsg=msg);    call lire_ok(ios, msg, 'sorties')

    if (len_trim(modele_force) > 0) modele = modele_force
    par%modele = code_modele(modele)
    par%q = q_potts; par%ising_multi = ising_multi
    if (par%modele == POTTS .and. par%q < 2) call arret('q_potts doit etre >= 2')
    if (T_min <= 0.0_dp .or. T_max <= T_min) call arret('il faut 0 < T_min < T_max')
    if (n_T < 3) call arret('n_T doit etre >= 3')
    if (n_H < 0) call arret('n_H doit etre >= 0')
    if (n_H > 0 .and. H_max <= 0.0_dp) call arret('H_max doit etre > 0 si n_H > 0')
    if (n_mesure < 2 .or. n_intervalle < 1 .or. n_ech < 1 .or. n_therm < 0) &
         call arret('n_mesure >= 2, n_intervalle >= 1, n_ech >= 1, n_therm >= 0')

    par%nT = n_T; par%nH = n_H
    allocate(par%T(n_T), par%H(0:n_H))
    do i = 1, n_T
       par%T(i) = T_min + (T_max - T_min)*real(i - 1, dp)/real(n_T - 1, dp)
    end do
    par%H(0) = 0.0_dp
    do i = 1, n_H
       par%H(i) = H_max*real(i, dp)/real(n_H, dp)
    end do
    par%n_therm = n_therm; par%n_mesure = n_mesure
    par%n_intervalle = n_intervalle; par%n_ech = n_ech
    par%graine = graine; par%equilibre = equilibre
    par%theta_D = theta_D; par%n_atomes = n_atomes; par%masse = masse_molaire
    par%dossier = dossier
    if (len_trim(dossier) == 0) &
         par%dossier = 'resultats_'//trim(par%systeme)//'_'//trim(nom_modele(par%modele))
  end subroutine lire_commun

  subroutine verifier_especes(par)
    type(parametres), intent(in) :: par
    integer :: a
    real(dp) :: S
    do a = 1, par%ns
       S = par%esp(a)%S
       if (S < 0.0_dp) call arret('spin negatif pour le site '//trim(par%esp(a)%nom))
       if (par%modele == ISING .and. par%ising_multi) then
          if (abs(2.0_dp*S - nint(2.0_dp*S)) > 1.0e-9_dp .or. S > 15.0_dp) call arret( &
               'Ising multi-niveaux : S doit etre entier ou demi-entier, site '//trim(par%esp(a)%nom))
       end if
    end do
    if (par%modele == POTTS .and. any(par%esp(1:par%ns)%D /= 0.0_dp)) &
         write(*, '(a)') ' Note : anisotropie D sans effet dans le modele de Potts, elle est ignoree.'
  end subroutine verifier_especes

end module mc_entree
