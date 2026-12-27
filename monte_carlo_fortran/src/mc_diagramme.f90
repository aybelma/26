! ======================================================================
!  mc_diagramme : diagramme de phase (p, T) a B = 0
!  p est n'importe quel parametre du groupe &materiau (J_AB, x_Bp, D_A...).
!  Pour chaque valeur de p : recuit complet, puis T_c, T_comp et ordre
!  magnetique a T_min.
! ======================================================================
module mc_diagramme
  use mc_outils
  use mc_reseau,     only: reseau, couche
  use mc_simulation
  use mc_analyse
  use mc_sorties
  use mc_entree,     only: verifier_especes
  implicit none
  private
  public :: calculer_diagramme, constructeur

  abstract interface
     ! Construit les especes et les reseaux a partir de &materiau ; surcharge
     ! est une affectation "nom = valeur" appliquee apres la lecture.
     subroutine constructeur(fichier, surcharge, par, res, couches)
       import :: parametres, reseau, couche
       character(len=*), intent(in) :: fichier, surcharge
       type(parametres), intent(inout) :: par
       type(reseau), allocatable, intent(out) :: res(:)
       type(couche), allocatable, intent(out) :: couches(:)
     end subroutine constructeur
  end interface

  integer, parameter :: NC_ECRIT = 2           ! T_comp ecrites par valeur de p

contains

  subroutine calculer_diagramme(par, fichier, construire)
    type(parametres), intent(inout) :: par
    character(len=*), intent(in) :: fichier
    procedure(constructeur) :: construire
    type(reseau), allocatable :: res(:)
    type(couche), allocatable :: couches(:)
    type(mesures) :: m
    type(analyse), allocatable :: r(:)
    character(len=40), allocatable :: phase(:)
    integer :: i, n
    n = size(par%p)
    allocate(r(n), phase(n))
    ! verifier toutes les valeurs avant de commencer un long calcul
    do i = 1, n
       call construire(fichier, affectation(par%nom_p, par%p(i)), par, res, couches)
       call verifier_especes(par)
    end do
    write(*, '(/,3a,i0,a)') '  Diagramme de phase : T en fonction de ', trim(par%nom_p), ' (', n, ' valeurs)'
    do i = 1, n
       call construire(fichier, affectation(par%nom_p, par%p(i)), par, res, couches)
       call simuler(par, res, m, muet=.true.)
       call analyser(par, m, r(i))
       phase(i) = decrire_phase(par, m%conc, r(i))
       write(*, '(3x,a,a,f10.4,a,f8.2,a,f8.2,2a)') trim(par%nom_p), ' =', par%p(i), &
            ' : T_c = ', merge(r(i)%Tc_chi, 0.0_dp, r(i)%Tc_chi_ok), ' K, T_comp = ', &
            merge(r(i)%T_comp(1), 0.0_dp, r(i)%n_comp > 0), ' K   (0 = absente)   ', trim(phase(i))
       flush(6)
    end do
    call ecrire(par, r, phase, m, res(1)%N, res(1)%n_formules)
  end subroutine calculer_diagramme

  function affectation(nom, x) result(c)
    ! "nom = valeur" ; un nombre entier est ecrit sans point decimal pour
    ! rester lisible aussi par les parametres entiers (L)
    character(len=*), intent(in) :: nom
    real(dp), intent(in) :: x
    character(len=60) :: c
    if (abs(x - nint(x)) < 1.0e-10_dp) then
       write(c, '(2a,i0)') trim(nom), ' = ', nint(x)
    else
       write(c, '(2a,es22.14)') trim(nom), ' = ', x
    end if
  end function affectation

  function decrire_phase(par, conc, r) result(c)
    ! Ordre a T_min : signe de chaque sous-reseau par rapport au premier
    ! sous-reseau ordonne ; "0" si |m| < 10 % du moment maximal
    type(parametres), intent(in) :: par
    real(dp), intent(in) :: conc(:)
    type(analyse), intent(in) :: r
    character(len=40) :: c
    integer :: a
    real(dp) :: signe, s
    c = ''; signe = 0.0_dp
    do a = 1, par%ns
       if (par%esp(a)%S <= 0.0_dp .or. conc(a) <= 0.0_dp) cycle
       s = r%msg_s(a)%v(1, 0)/(par%esp(a)%g*par%esp(a)%S)
       if (abs(s) < 0.1_dp) then
          c = trim(c)//' '//trim(par%esp(a)%nom)//':0'
          cycle
       end if
       if (signe == 0.0_dp) signe = sign(1.0_dp, s)
       c = trim(c)//' '//trim(par%esp(a)%nom)//merge(':+', ':-', s*signe > 0.0_dp)
    end do
    c = adjustl(c)
  end function decrire_phase

  ! --------------------------------------------------------------------
  subroutine ecrire(par, r, phase, m, N, n_formules)
    type(parametres), intent(in) :: par
    type(analyse), intent(in) :: r(:)
    character(len=*), intent(in) :: phase(:)
    type(mesures), intent(in) :: m
    integer, intent(in) :: N, n_formules
    integer :: u, i, k, a, it

    call ouvrir(par, 'diagramme.dat', u)
    write(u, '(3a)') '# Diagramme de phase a B = 0 : temperatures (K) en fonction de ', trim(par%nom_p), &
         ' ; NaN = absente'
    write(u, '(a)') '# p  T_c(chi)  err  T_c(C)  err  T_comp1  err  T_comp2  err  |M|(T_min)  "ordre a T_min"'
    do i = 1, size(r)
       write(u, '(*(es15.6e3))', advance='no') par%p(i), &
            valeur(r(i)%Tc_chi, r(i)%Tc_chi_ok), valeur(r(i)%eTc_chi, r(i)%Tc_chi_ok), &
            valeur(r(i)%Tc_C, r(i)%Tc_C_ok), valeur(r(i)%eTc_C, r(i)%Tc_C_ok), &
            (valeur(r(i)%T_comp(k), r(i)%n_comp >= k), valeur(r(i)%e_comp(k), r(i)%n_comp >= k), &
            k = 1, NC_ECRIT), r(i)%Mabs%v(1, 0)
       write(u, '(3a)') '  "', trim(phase(i)), '"'
    end do
    close(u)

    call ouvrir(par, 'aimantation_p.dat', u)
    write(u, '(3a)') '# Aimantation a B = 0, un bloc par valeur de ', trim(par%nom_p), ' (gnuplot : index)'
    do i = 1, size(r)
       if (i > 1) write(u, '(/)')
       write(u, '(a,i0,4a)') '# index ', i - 1, ' : ', trim(par%nom_p), ' = ', texte(par%p(i))
       write(u, '(a)', advance='no') '# T(K)  <|M|>  err  M_signee  err'
       do a = 1, par%ns
          write(u, '(3a)', advance='no') '  m_', trim(par%esp(a)%nom), '_signee  err'
       end do
       write(u, *)
       do it = 1, par%nT
          write(u, FMT_DAT) par%T(it), r(i)%Mabs%v(it,0), r(i)%Mabs%e(it,0), r(i)%Msg%v(it,0), &
               r(i)%Msg%e(it,0), (r(i)%msg_s(a)%v(it,0), r(i)%msg_s(a)%e(it,0), a = 1, par%ns)
       end do
    end do
    close(u)

    call ouvrir(par, 'resume.txt', u)
    call resume(u); close(u)
    call resume(6)
    call figures()

  contains

    elemental function valeur(x, present_) result(y)
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      real(dp), intent(in) :: x
      logical, intent(in) :: present_
      real(dp) :: y
      y = x
      if (.not. present_) y = ieee_value(1.0_dp, ieee_quiet_nan)
    end function valeur

    subroutine resume(v)
      integer, intent(in) :: v
      character(len=9) :: t1, t2, tcp
      write(v, '(/,a)') '=========== DIAGRAMME DE PHASE ==========='
      write(v, '(3a)') '  (parametres affiches pour la derniere valeur de ', trim(par%nom_p), ')'
      call afficher_parametres(v, par, N, n_formules, m%conc)
      write(v, '(a,f0.2,a)') '  T en K ; resolution limitee par le pas en temperature (', par%T(2) - par%T(1), ' K)'
      write(v, '(3x,a10,a)') adjustr(par%nom_p(1:10)), &
           '   T_c(chi)     T_c(C)     T_comp   |M|(T_min)   ordre a T_min'
      do i = 1, size(r)
         t1 = '        -'; t2 = t1; tcp = t1
         if (r(i)%Tc_chi_ok) write(t1, '(f9.2)') r(i)%Tc_chi
         if (r(i)%Tc_C_ok)   write(t2, '(f9.2)') r(i)%Tc_C
         if (r(i)%n_comp > 0) write(tcp, '(f9.2)') r(i)%T_comp(1)
         write(v, '(f13.4,3(2x,a9),f13.4,3x,a)') par%p(i), t1, t2, tcp, r(i)%Mabs%v(1, 0), trim(phase(i))
      end do
      write(v, '(a)') '  T_c absent : pas de maximum de chi ou de C entre T_min et T_max (augmenter T_max ?).'
      write(v, '(a,/)') '=========================================='
    end subroutine resume

    subroutine figures()
      integer :: j, nb, k_
      character(len=30) :: ti
      real(dp) :: marge
      character(len=40) :: nom
      nom = protege(par%nom_p)
      call ouvrir(par, 'tracer.gp', u)
      call entete_gnuplot(u, par)
      ! 1. diagramme (p, T)
      write(u, '(/,a)') 'set output "01_diagramme_de_phase.png"'
      write(u, '(3a)') 'set xlabel "', trim(nom), '"'
      write(u, '(a)') 'set ylabel "T (K)"'
      write(u, '(a)') 'set yrange [0:*]'
      marge = 0.04_dp*(par%p(size(par%p)) - par%p(1))
      write(u, '(a,es14.6,a,es14.6,a)') 'set xrange [', par%p(1) - marge, ':', par%p(size(par%p)) + marge, ']'
      write(u, '(a)') 'set offsets 0, 0, graph 0.18, 0'
      write(u, '(a)') 'set label 1 "paramagnétique" at graph 0.5, 0.95 center tc rgb "#666666"'
      write(u, '(a)') 'set label 2 "phase ordonnée" at graph 0.5, 0.05 center tc rgb "#666666"'
      write(u, '(a)', advance='no') 'plot "diagramme.dat" using 1:2:3 with yerrorlines lc rgb "#257de0" '// &
           'pt 7 ps 1.4 title "T_c (pic de χ)", "" using 1:4:5 with yerrorlines lc rgb "#f47230" '// &
           'pt 5 ps 1.2 dt 2 title "T_c (pic de C)"'
      if (any(r%n_comp > 0)) write(u, '(a)', advance='no') &
           ', "" using 1:6:7 with yerrorlines lc rgb "#00b894" pt 9 ps 1.5 title "T_{comp}"'
      if (any(r%n_comp > 1)) write(u, '(a)', advance='no') &
           ', "" using 1:8:9 with yerrorlines lc rgb "#00b894" pt 8 ps 1.5 dt 3 title "T_{comp,2}"'
      write(u, *)
      write(u, '(a)') 'unset label; unset offsets; set yrange [*:*]'
      ! 2. aimantation signee pour 6 valeurs de p au plus
      write(u, '(/,a)') 'set output "02_aimantation_selon_p.png"'
      write(u, '(a)') 'set xlabel "T (K)"'
      write(u, '(a,f0.3,a)') 'set xrange [0:', par%T(par%nT), ']'
      write(u, '(a)') 'set ylabel "|M| (μ_B/formule)"'
      nb = min(6, size(r))
      do j = 1, nb
         k_ = 1 + nint(real((j - 1)*(size(r) - 1), dp)/real(nb - 1, dp))
         ti = texte(par%p(k_))
         write(u, '(a)', advance='no') merge('plot ', '     ', j == 1)
         write(u, '(a,i0,a,i0,7a)', advance='no') ' "aimantation_p.dat" index ', k_ - 1, &
              ' using 1:2 with linespoints ps 1.0 pt ', FORME_SERIE(j), ' lc rgb "', &
              RAMPE(1 + nint(7.0_dp*(j - 1)/real(nb - 1, dp))), '" title "', trim(nom), ' = ', &
              trim(ti), '"'
         if (j < nb) write(u, '(a)') ', \'
      end do
      write(u, *)
      write(u, '(a)') 'unset output'
      close(u)
    end subroutine figures

    pure function protege(c) result(s)
      ! J_ABp -> J_{ABp} pour l'affichage gnuplot
      character(len=*), intent(in) :: c
      character(len=len(c) + 2) :: s
      integer :: k_
      k_ = index(c, '_')
      if (k_ > 0) then
         s = c(1:k_)//'{'//trim(c(k_+1:))//'}'
      else
         s = c
      end if
    end function protege

  end subroutine ecrire

end module mc_diagramme
