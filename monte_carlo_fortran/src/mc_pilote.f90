! ======================================================================
!  mc_pilote : enchainement commun aux deux programmes
! ======================================================================
module mc_pilote
  use mc_outils
  use mc_entree
  use mc_reseau
  use mc_simulation
  use mc_analyse
  use mc_sorties
  use mc_hysteresis
  use mc_diagramme
  implicit none
  private
  public :: executer

contains

  subroutine executer(titre, systeme, n_atomes, construire)
    character(len=*), intent(in) :: titre, systeme
    integer, intent(in) :: n_atomes             ! atomes par formule
    procedure(constructeur) :: construire
    type(parametres) :: par
    type(reseau), allocatable :: res(:)
    type(couche), allocatable :: couches(:)
    type(mesures) :: m
    type(analyse) :: r
    character(len=200) :: fichier, modele_force, mode_force
    integer :: u, ios

    call arguments('entrees/'//systeme//'.nml', fichier, modele_force, mode_force)
    open(newunit=u, file=trim(fichier), status='old', action='read', iostat=ios)
    if (ios /= 0) call arret('fichier introuvable : '//trim(fichier))
    par%systeme = systeme; par%n_atomes = n_atomes
    call lire_commun(u, modele_force, mode_force, par)
    close(u)

    call construire(fichier, '', par, res, couches)
    call verifier_especes(par)
    if (par%modele == POTTS .and. any(par%esp(1:par%ns)%D /= 0.0_dp)) &
         write(*, '(a)') ' Note : anisotropie D sans effet dans le modele de Potts, elle est ignoree.'
    call preparer_dossier(par)
    write(*, '(/,3a,/)') ' === Monte Carlo : ', titre, ' ==='
    call afficher_parametres(6, par, res(1)%N, res(1)%n_formules, &
         real(res(1)%nsite, dp)/res(1)%n_formules)
    write(*, '(a)') '  Coordination moyenne (echantillon 1)'
    call afficher_coordination(res(1), par%esp, par%ns, couches)
    write(*, *)

    select case (par%mode)
    case (MODE_DIAGRAMME)
       call calculer_diagramme(par, fichier, construire)
    case (MODE_HYSTERESIS)
       call calculer_hysteresis(par, res)
    case default
       call simuler(par, res, m)
       call analyser(par, m, r)
       call ecrire_resultats(par, m, r, res(1)%N, res(1)%n_formules)
    end select
    write(*, '(a,/)') ' Fichiers ecrits dans '//trim(par%dossier)//'/ ; figures : cd '// &
         trim(par%dossier)//' && gnuplot tracer.gp'
  end subroutine executer

end module mc_pilote
