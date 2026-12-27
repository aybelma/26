! ======================================================================
!  mc_sorties : fichiers de donnees, resume et script gnuplot
! ======================================================================
module mc_sorties
  use mc_outils
  use mc_simulation, only: mesures
  use mc_analyse
  implicit none
  private
  public :: preparer_dossier, ecrire_resultats, afficher_parametres
  public :: ouvrir, entete_gnuplot, FMT_DAT, COUL, RAMPE, FORME, FORME_SERIE

  ! styles des figures : une couleur fixe par site ; un seul bleu, du clair au
  ! fonce, pour les series ordonnees (champs, temperatures, parametre balaye)
  character(len=7), parameter :: COUL(4) = ['#257de0', '#f47230', '#00b894', '#f2a600']
  character(len=7), parameter :: RAMPE(8) = ['#84b9f3', '#6aabf1', '#519ced', '#338ced', &
       '#2370cd', '#1b64be', '#0f4a96', '#0e3d7e']
  integer, parameter :: FORME(4) = [7, 5, 9, 11], FORME_SERIE(6) = [6, 7, 4, 5, 8, 9]

  character(len=*), parameter :: FMT_DAT = '(*(es15.6e3))'

contains

  subroutine preparer_dossier(par)
    ! Cree le dossier et verifie, avant le calcul, qu'on peut y ecrire
    type(parametres), intent(in) :: par
    integer :: u, ios
    open(newunit=u, file=trim(par%dossier)//'/resume.txt', status='replace', iostat=ios)
    if (ios /= 0) then
       call execute_command_line('mkdir "'//trim(par%dossier)//'"')
       open(newunit=u, file=trim(par%dossier)//'/resume.txt', status='replace', iostat=ios)
       if (ios /= 0) call arret('impossible d''ecrire dans le dossier '//trim(par%dossier))
    end if
    close(u)
  end subroutine preparer_dossier

  subroutine ouvrir(par, nom, u)
    type(parametres), intent(in) :: par
    character(len=*), intent(in) :: nom
    integer, intent(out) :: u
    integer :: ios
    open(newunit=u, file=trim(par%dossier)//'/'//nom, status='replace', iostat=ios)
    if (ios /= 0) call arret('ecriture impossible : '//trim(par%dossier)//'/'//nom)
  end subroutine ouvrir

  subroutine afficher_parametres(u, par, N, n_formules, conc)
    integer, intent(in) :: u, N, n_formules
    type(parametres), intent(in) :: par
    real(dp), intent(in) :: conc(:)
    integer :: a
    write(u, '(a,a)')     '  Systeme            : ', trim(par%systeme)
    write(u, '(a,a)')     '  Modele de spin     : ', trim(nom_modele(par%modele))
    if (par%modele == POTTS) write(u, '(a,i0)') '  Etats de Potts q   : ', par%q
    if (par%modele == ISING) write(u, '(a,a)')  '  Niveaux d''Ising    : ', &
         trim(merge('-S,-S+1,...,+S', 'deux : -S,+S  ', par%ising_multi))
    write(u, '(a,i0,a,i0)') '  Sites / formules   : ', N, ' / ', n_formules
    write(u, '(a,f8.2,a,f8.2,a,i0,a)') '  Temperature        : ', par%T(1), ' a ', par%T(par%nT), &
         ' K (', par%nT, ' points)'
    write(u, '(a,f8.3,a,i0,a)') '  Champ              : 0 a ', par%H(par%nH), ' T (', par%nH + 1, ' valeurs)'
    write(u, '(a,i0,a,i0,a,i0)') '  MCS therm./mesures : ', par%n_therm, ' / ', par%n_mesure, &
         ' x ', par%n_intervalle
    write(u, '(a,i0,a,i0)') '  Echantillons       : ', par%n_ech, '   graine ', par%graine
    write(u, '(/,a)') '  site      sites/formule     S        g       D (K)    moment max (mu_B)'
    do a = 1, par%ns
       write(u, '(3x,a8,f10.4,4x,f8.2,f9.3,f11.3,f14.3)') par%esp(a)%nom, conc(a), par%esp(a)%S, &
            par%esp(a)%g, par%esp(a)%D, par%esp(a)%g*par%esp(a)%S
    end do
    write(u, *)
  end subroutine afficher_parametres

  subroutine ecrire_resultats(par, m, r, N, n_formules)
    type(parametres), intent(in) :: par
    type(mesures), intent(in) :: m
    type(analyse), intent(in) :: r
    integer, intent(in) :: N, n_formules
    integer :: u, it, h, a
    real(dp) :: ks, chi, x

    ! ---- aimantation totale ----
    call ouvrir(par, 'aimantation.dat', u)
    write(u, '(a)') '# Aimantation totale (mu_B/formule), un bloc par champ (gnuplot : index)'
    do h = 0, par%nH
       call bloc(u, h, par%H(h))
       write(u, '(a)') '# T(K)  <|M|>  err  M_signee  err  M_parallele_au_champ  err  U4_Binder  err'
       do it = 1, par%nT
          write(u, FMT_DAT) par%T(it), r%Mabs%v(it,h), r%Mabs%e(it,h), r%Msg%v(it,h), r%Msg%e(it,h), &
               r%Mh%v(it,h), r%Mh%e(it,h), r%U4%v(it,h), r%U4%e(it,h)
       end do
    end do
    close(u)

    ! ---- aimantation par site ----
    call ouvrir(par, 'aimantation_sites.dat', u)
    write(u, '(a)') '# Aimantation par site (mu_B/site), un bloc par champ'
    write(u, '(3a)') '# signee : projection sur la direction du sous-reseau ', &
         trim(par%esp(r%ref)%nom), ' (reference)'
    do h = 0, par%nH
       call bloc(u, h, par%H(h))
       write(u, '(a)', advance='no') '# T(K)'
       do a = 1, par%ns
          write(u, '(5a)', advance='no') '  <|m_', trim(par%esp(a)%nom), '|>  err  m_', &
               trim(par%esp(a)%nom), '_signee  err'
       end do
       write(u, *)
       do it = 1, par%nT
          write(u, FMT_DAT) par%T(it), (r%ms(a)%v(it,h), r%ms(a)%e(it,h), r%msg_s(a)%v(it,h), &
               r%msg_s(a)%e(it,h), a = 1, par%ns)
       end do
    end do
    close(u)

    ! ---- susceptibilite ----
    call ouvrir(par, 'susceptibilite.dat', u)
    write(u, '(a)') '# Susceptibilite (emu/(mol.Oe)), un bloc par champ'
    write(u, '(a)') '# chi_tot  = (<M2>-<M_signee>2)/(k_B T)   ; chi_site = (<m2>-<|m|>2)/(k_B T)'
    write(u, '(a)') '# chi_para = <M2>/(d k_B T) : a utiliser pour T > T_c a B = 0 (Curie-Weiss)'
    write(u, '(a)') '# La somme des chi_site differe de chi_tot (termes croises entre sites).'
    do h = 0, par%nH
       call bloc(u, h, par%H(h))
       write(u, '(a)', advance='no') '# T(K)  chi_tot  err  chi_para  err  1/chi_para'
       do a = 1, par%ns
          write(u, '(3a)', advance='no') '  chi_', trim(par%esp(a)%nom), '  err'
       end do
       write(u, *)
       do it = 1, par%nT
          chi = r%chi_para%v(it,h)
          write(u, FMT_DAT) par%T(it), r%chi%v(it,h), r%chi%e(it,h), chi, r%chi_para%e(it,h), &
               1.0_dp/max(chi, 1.0e-30_dp), (r%chis(a)%v(it,h), r%chis(a)%e(it,h), a = 1, par%ns)
       end do
    end do
    close(u)

    ! ---- thermodynamique ----
    call ouvrir(par, 'thermodynamique.dat', u)
    write(u, '(a)') '# Partie magnetique, par mole de formules, un bloc par champ'
    write(u, '(a)') '# DeltaH = H(T) - H(T_min) : variation d''enthalpie (integrale de C dT)'
    do h = 0, par%nH
       call bloc(u, h, par%H(h))
       write(u, '(a)') '# T(K)  E(J/mol)  err  C(J/mol/K)  err  S(J/mol/K)  err  DeltaH(J/mol)  err'
       do it = 1, par%nT
          write(u, FMT_DAT) par%T(it), r%E%v(it,h), r%E%e(it,h), r%C%v(it,h), r%C%e(it,h), &
               r%S%v(it,h), r%S%e(it,h), r%dH%v(it,h), r%dH%e(it,h)
       end do
    end do
    close(u)

    if (par%nH > 0) then
       ! ---- magnetocalorique ----
       ks = r%f_masse
       call ouvrir(par, 'magnetocalorique.dat', u)
       write(u, '(a)') '# Variation d''entropie magnetique, champ 0 -> B, un bloc par champ'
       write(u, '(a)') '# unite de -dS_M : '//trim(merge('J/(kg.K) ', 'J/(mol.K)', par%masse > 0.0_dp))
       write(u, '(a)') '# Maxwell : int (dM/dT) dB ; directe : S(T,0) - S(T,B)'
       do h = 1, par%nH
          call bloc(u, h - 1, par%H(h))
          write(u, '(a)') '# T(K)  -dS_M(Maxwell)  err  -dS_M(directe)  err  dT_ad(K)  err'
          do it = 1, par%nT
             write(u, FMT_DAT) par%T(it), ks*r%dSmax%v(it,h), ks*r%dSmax%e(it,h), ks*r%dSdir%v(it,h), &
                  ks*r%dSdir%e(it,h), r%dTad%v(it,h), r%dTad%e(it,h)
          end do
       end do
       close(u)

       ! ---- isothermes ----
       call ouvrir(par, 'isothermes.dat', u)
       write(u, '(a)') '# Isothermes M(B), un bloc par temperature ; M2 et B/M : trace d''Arrott'
       do it = 1, par%nT
          if (it > 1) write(u, '(/)')
          write(u, '(a,i0,a,f9.3,a)') '# index ', it - 1, ' : T = ', par%T(it), ' K'
          write(u, '(a)') '# B(T)  M(mu_B/formule)  err  M2  B/M      (B=0 : aimantation spontanee)'
          x = abs(r%Msg%v(it,0))
          write(u, FMT_DAT) 0.0_dp, x, r%Msg%e(it,0), x*x, 0.0_dp
          do h = 1, par%nH
             write(u, FMT_DAT) par%H(h), r%Mh%v(it,h), r%Mh%e(it,h), r%Mh%v(it,h)**2, &
                  par%H(h)/sign(max(abs(r%Mh%v(it,h)), 1.0e-30_dp), r%Mh%v(it,h))
          end do
       end do
       close(u)
    end if

    call ouvrir(par, 'resume.txt', u)
    call ecrire_resume(u, par, m, r, N, n_formules)
    close(u)
    call ecrire_resume(6, par, m, r, N, n_formules)
    call ecrire_gnuplot(par, m, r)
  end subroutine ecrire_resultats

  subroutine bloc(u, ind, B)
    integer, intent(in) :: u, ind
    real(dp), intent(in) :: B
    if (ind > 0) write(u, '(/)')
    write(u, '(a,i0,a,f8.3,a)') '# index ', ind, ' : B = ', B, ' T'
  end subroutine bloc

  subroutine ecrire_resume(u, par, m, r, N, n_formules)
    integer, intent(in) :: u, N, n_formules
    type(parametres), intent(in) :: par
    type(mesures), intent(in) :: m
    type(analyse), intent(in) :: r
    integer :: h, k, a
    real(dp) :: pas
    character(len=9) :: un
    pas = par%T(2) - par%T(1)
    write(u, '(/,a)') '================ RESUME ================'
    call afficher_parametres(u, par, N, n_formules, m%conc)
    write(u, '(a)') '  --- Temperatures caracteristiques (B = 0) ---'
    if (r%Tc_C_ok) then
       write(u, '(a,f9.2,a,f0.2,a)') '  T_c (pic de C)                  : ', r%Tc_C, ' K  (pas en T : ', pas, ' K)'
    else
       write(u, '(a)') '  T_c (pic de C)                  : pas de maximum dans la plage de T'
    end if
    if (r%Tc_chi_ok) then
       write(u, '(a,a8,a,f9.2,a)') '  T_c (pic de chi du site ', par%esp(r%ref)%nom, '): ', r%Tc_chi, ' K'
    else
       write(u, '(a)') '  T_c (pic de chi)                : pas de maximum dans la plage de T'
    end if
    if (r%n_comp == 0) then
       write(u, '(a)') '  Temperature de compensation     : aucune detectee'
    else
       do k = 1, r%n_comp
          write(u, '(a,i0,a,f9.2,a)', advance='no') '  Temperature de compensation ', k, '   : ', r%T_comp(k), ' K'
          if (par%n_ech > 1) write(u, '(a,f6.2,a)', advance='no') '  (+-', r%e_comp(k), ' statistique)'
          write(u, *)
       end do
    end if
    write(u, '(/,a,f0.2,a)') '  --- Etat a T_min = ', par%T(1), ' K, B = 0 ---'
    write(u, '(a,f10.4,a)') '  |M| total   : ', r%Mabs%v(1,0), ' mu_B/formule'
    do a = 1, par%ns
       if (par%esp(a)%S <= 0.0_dp .or. m%conc(a) <= 0.0_dp) cycle
       write(u, '(a,a8,a,f10.4,a,f10.4,a)') '  site ', par%esp(a)%nom, ' : m = ', r%msg_s(a)%v(1,0), &
            ' mu_B/site   (|m| = ', r%ms(a)%v(1,0), ')'
    end do
    write(u, '(a,f10.4,a)') '  S(T infinie): ', r%S_inf, ' J/(mol.K)'
    write(u, '(a,f10.4,a)') '  S(T_min)    : ', r%S%v(1,0), ' J/(mol.K)'
    if (par%modele == XY .or. par%modele == HEISENBERG) write(u, '(a)') &
         '    (spins classiques : S definie a une constante pres, peut etre negative a basse T)'
    if (par%nH > 0) then
       un = merge('J/(kg.K) ', 'J/(mol.K)', par%masse > 0.0_dp)
       write(u, '(/,3a)') '  --- Effet magnetocalorique (Maxwell), -dS_M en ', trim(un), ' ---'
       call table_pics('maximum global', r%pic)
       if (r%Tc_chi_ok) call table_pics('maximum au voisinage de T_c', r%pic_Tc)
       write(u, '(a,f0.2,a,es9.2,1x,a)') '  Controle : ecart quadratique moyen Maxwell / calcul direct a ', &
            par%H(par%nH), ' T : ', r%ecart*r%f_masse, trim(un)
    end if
    if (par%n_ech == 1) write(u, '(/,a)') '  Note : n_ech = 1, les barres d''erreur ne sont pas calculees (0).'
    write(u, '(a,/)') '========================================'

  contains

    subroutine table_pics(titre, p)
      character(len=*), intent(in) :: titre
      type(pic_mc), intent(in) :: p(:)
      write(u, '(3a)') '  ', titre, ' :'
      write(u, '(a)') '   B (T)    -dS_max    T_pic (K)       RCP          RC     T1 (K)    T2 (K)'
      do h = 1, par%nH
         if (p(h)%ok) then
            write(u, '(f8.3,f11.5,f13.2,2f12.4,2f10.2)') par%H(h), p(h)%y*r%f_masse, p(h)%T, &
                 p(h)%RCP*r%f_masse, p(h)%RC*r%f_masse, p(h)%T1, p(h)%T2
         else
            write(u, '(f8.3,f11.5,f13.2,a)') par%H(h), p(h)%y*r%f_masse, p(h)%T, &
                 '     largeur a mi-hauteur hors plage de T'
         end if
      end do
    end subroutine table_pics

  end subroutine ecrire_resume

  subroutine entete_gnuplot(u, par)
    integer, intent(in) :: u
    type(parametres), intent(in) :: par
    write(u, '(a)') '# Utilisation : cd '//trim(par%dossier)//' && gnuplot tracer.gp'
    write(u, '(a)') 'set encoding utf8'
    write(u, '(a)') 'set terminal pngcairo size 1500,1050 font "Sans,24" linewidth 2 background "white"'
    write(u, '(a)') 'set border 3 lc rgb "#666666" lw 0.7'
    write(u, '(a)') 'set tics nomirror tc rgb "#444444"'
    write(u, '(a)') 'set grid lc rgb "#e2e2e2" lt 1 lw 0.5'
    write(u, '(a)') 'set key outside top center horizontal noopaque samplen 2'
  end subroutine entete_gnuplot

  subroutine ecrire_gnuplot(par, m, r)
    type(parametres), intent(in) :: par
    type(mesures), intent(in) :: m
    type(analyse), intent(in) :: r
    integer :: u, a, k, nc, i, n_iso
    character(len=60) :: ti
    character(len=20) :: un
    logical :: actif(NS_MAX)

    actif = .false.
    do a = 1, par%ns
       actif(a) = par%esp(a)%S > 0.0_dp .and. m%conc(a) > 0.0_dp
    end do
    un = merge('J kg^{-1} K^{-1}   ', 'J mol^{-1} K^{-1}  ', par%masse > 0.0_dp)

    call ouvrir(par, 'tracer.gp', u)
    call entete_gnuplot(u, par)
    write(u, '(a)') 'set xlabel "T (K)"'
    write(u, '(a,f0.3,a)') 'set xrange [0:', par%T(par%nT), ']'
    write(u, '(a)') 'set style data lines'
    call reperes()

    ! 1. aimantation totale
    call figure(u, '01_aimantation_totale', 'M (μ_B/formule)')
    write(u, '(a)') 'set xzeroaxis lc rgb "#666666" lt 1 lw 0.5'
    write(u, '(a)') 'plot "aimantation.dat" index 0 using 1:2:3 with yerrorlines lc rgb "#191919" pt 7 ps 1.1 '// &
         'title "|M|", \'
    write(u, '(a)') '     "" index 0 using 1:4:5 with yerrorlines lc rgb "#257de0" pt 6 ps 1.1 dt 2 title "M signée"'

    ! 2. aimantation par site
    call figure(u, '02_aimantation_sites', 'm par site (μ_B/site), M (μ_B/formule)')
    write(u, '(a)', advance='no') 'plot "aimantation.dat" index 0 using 1:4 with lines '// &
         'lc rgb "#191919" lw 1.3 dt 2 title "M totale"'
    do a = 1, par%ns
       if (.not. actif(a)) cycle
       write(u, '(a)') ', \'
       nc = 4*a
       write(u, '(a,i0,a,i0,3a,i0,3a)', advance='no') '     "aimantation_sites.dat" index 0 using 1:', nc, ':', nc + 1, &
            ' with yerrorlines lc rgb "', COUL(a), '" pt ', FORME(a), ' ps 1.2 title "', trim(par%esp(a)%nom), '"'
    end do
    write(u, *)

    ! 3. susceptibilite totale
    call figure(u, '03_susceptibilite', 'χ (emu mol^{-1} Oe^{-1})')
    write(u, '(a)') 'plot "susceptibilite.dat" index 0 using 1:2:3 with yerrorlines lc rgb "#257de0" pt 7 ps 1.1 notitle'

    ! 4. susceptibilite par site
    call figure(u, '04_susceptibilite_sites', 'χ par site (emu mol^{-1} Oe^{-1})')
    i = 0
    do a = 1, par%ns
       if (.not. actif(a)) cycle
       nc = 5 + 2*a
       if (i > 0) write(u, '(a)') ', \'
       write(u, '(a)', advance='no') trim(merge('plot ', '     ', i == 0))
       write(u, '(a,i0,a,i0,3a,i0,3a)', advance='no') ' "susceptibilite.dat" index 0 using 1:', nc, ':', nc + 1, &
            ' with yerrorlines lc rgb "', COUL(a), '" pt ', FORME(a), ' ps 1.2 title "', trim(par%esp(a)%nom), '"'
       i = i + 1
    end do
    write(u, *)

    ! 5. inverse de la susceptibilite dans la phase paramagnetique
    if (r%Tc_chi_ok) then
       call figure(u, '05_inverse_susceptibilite', '1/χ (mol Oe emu^{-1})')
       write(u, '(a,f0.3,a,f0.3,a)') 'set xrange [', r%Tc_chi, ':', par%T(par%nT), ']'
       write(u, '(a)') 'unset arrow; unset label'
       write(u, '(a)') 'plot "susceptibilite.dat" index 0 using 1:6 with linespoints lc rgb "#257de0" pt 7 ps 1.1 notitle'
       write(u, '(a,f0.3,a)') 'set xrange [0:', par%T(par%nT), ']'
       call reperes()
    end if

    ! 6-8. chaleur specifique, entropie, enthalpie
    call figure(u, '06_chaleur_specifique', 'C_{mag} (J mol^{-1} K^{-1})')
    write(u, '(a)') 'plot "thermodynamique.dat" index 0 using 1:4:5 with yerrorlines lc rgb "#257de0" pt 7 ps 1.1 notitle'
    call figure(u, '07_entropie', 'S_{mag} (J mol^{-1} K^{-1})')
    write(u, '(a,f0.4,a,f0.4,a)') 'set yrange [', min(0.0_dp, 1.1_dp*minval(r%S%v(:,0))), ':', 1.17_dp*r%S_inf, ']'
    write(u, '(a,f0.4,a)') 'plot "thermodynamique.dat" index 0 using 1:6:7 with yerrorlines lc rgb "#257de0" '// &
         'pt 7 ps 1.1 title "S_{mag}", ', r%S_inf, ' with lines dt 2 lc rgb "#666666" title "S (T infinie)"'
    write(u, '(a)') 'set yrange [*:*]'
    call figure(u, '08_enthalpie', 'ΔH = H(T) - H(T_{min}) (J mol^{-1})')
    write(u, '(a)') 'plot "thermodynamique.dat" index 0 using 1:8:9 with yerrorlines lc rgb "#257de0" pt 7 ps 1.1 notitle'

    ! 9-11. magnetocalorique et isothermes
    if (par%nH > 0) then
       call figure(u, '09_variation_entropie', '-ΔS_M ('//trim(un)//')')
       write(u, '(a)') 'set title "traits : Maxwell ; points : S(T,0) - S(T,B)" font ",20" tc rgb "#666666"'
       call courbes_champ('"magnetocalorique.dat"', '1:2', 'lines lw 1.4', .true.)
       write(u, '(a)') ', \'
       call courbes_champ('"magnetocalorique.dat"', '1:4', 'points pt 6 ps 1.0', .false.)
       write(u, *)
       write(u, '(a)') 'unset title'
       call figure(u, '10_dT_adiabatique', 'ΔT_{ad} (K)')
       call courbes_champ('"magnetocalorique.dat"', '1:6', 'lines lw 1.4', .true.)
       write(u, *)
       write(u, '(a)') 'unset arrow'
       write(u, '(a)') 'unset label'
       call figure(u, '11_isothermes', 'M (μ_B/formule)')
       write(u, '(a)') 'set xlabel "B (T)"'
       write(u, '(a,f0.3,a)') 'set xrange [0:', par%H(par%nH), ']'
       n_iso = min(6, par%nT)
       do i = 1, n_iso
          k = 1 + nint(real((i - 1)*(par%nT - 1), dp)/real(max(n_iso - 1, 1), dp))
          write(ti, '(i0,a)') nint(par%T(k)), ' K'
          write(u, '(a)', advance='no') trim(merge('plot ', '     ', i == 1))
          write(u, '(a,i0,a,i0,5a)', advance='no') ' "isothermes.dat" index ', k - 1, &
               ' using 1:2 with linespoints ps 1.2 pt ', FORME_SERIE(i), ' lc rgb "', &
               RAMPE(1 + nint(real((i - 1)*7, dp)/real(max(n_iso - 1, 1), dp))), '" title "', trim(ti), '"'
          if (i < n_iso) write(u, '(a)') ', \'
       end do
       write(u, *)
    end if
    write(u, '(a)') 'unset output'
    close(u)

  contains

    subroutine reperes()
      ! traits verticaux a T_c et T_comp
      if (r%Tc_chi_ok) then
         write(u, '(a,f0.3,a,f0.3,a)') 'set arrow 1 from first ', r%Tc_chi, ', graph 0 to first ', &
              r%Tc_chi, ', graph 1 nohead dt 2 lc rgb "#9c9c9c" lw 0.8'
         write(u, '(a,i0,a,f0.3,a)') 'set label 1 "T_c = ', nint(r%Tc_chi), ' K" at first ', r%Tc_chi, &
              ', graph 0.97 offset 0.5,0 tc rgb "#444444" font ",20"'
      end if
      do k = 1, r%n_comp
         write(u, '(a,i0,a,f0.3,a,f0.3,a)') 'set arrow ', k + 1, ' from first ', r%T_comp(k), &
              ', graph 0 to first ', r%T_comp(k), ', graph 1 nohead dt 3 lc rgb "#9c9c9c" lw 0.8'
         write(u, '(a,i0,a,i0,a,f0.3,a)') 'set label ', k + 1, ' "T_{comp} = ', nint(r%T_comp(k)), &
              ' K" at first ', r%T_comp(k), ', graph 0.91 offset 0.5,0 tc rgb "#444444" font ",20"'
      end do
    end subroutine reperes

    subroutine figure(un_, nom, ylab)
      integer, intent(in) :: un_
      character(len=*), intent(in) :: nom, ylab
      write(un_, '(/,3a)') 'set output "', nom, '.png"'
      write(un_, '(3a)') 'set ylabel "', ylab, '"'
    end subroutine figure

    subroutine courbes_champ(fichier, cols, style, premier)
      ! au plus 6 champs traces, regulierement espaces, le dernier inclus
      character(len=*), intent(in) :: fichier, cols, style
      logical, intent(in) :: premier
      integer :: j, nb, ih
      nb = min(6, par%nH)
      do j = 1, nb
         ih = nint(real(j*par%nH, dp)/real(nb, dp))
         write(ti, '(a,f0.2,a)') 'title "', par%H(ih), ' T"'
         if (par%H(ih) < 1.0_dp) write(ti, '(a,f4.2,a)') 'title "', par%H(ih), ' T"'
         if (.not. premier) ti = 'notitle'
         write(u, '(a)', advance='no') trim(merge('plot ', '     ', j == 1 .and. premier))
         write(u, '(3a,i0,8a)', advance='no') ' ', fichier, ' index ', ih - 1, ' using ', cols, ' with ', style, &
              ' lc rgb "', RAMPE(1 + nint(real(j*7, dp)/real(nb, dp))), '" ', trim(ti)
         if (j < nb) write(u, '(a)') ', \'
      end do
    end subroutine courbes_champ

  end subroutine ecrire_gnuplot

end module mc_sorties
