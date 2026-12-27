#!/bin/sh
# ======================================================================
#  Validation sur des cas a solution connue (make test)
#   1. spins libres avec anisotropie sous champ : solution exacte
#   2. cumulant de Binder au T_c connu de la litterature (reseaux cubique
#      simple, diamant, pyrochlore) : valeur universelle attendue
#      (Potts q=2 avec J double = Ising)
#   3. champ coercitif dans la limite T -> 0
#   4. diagramme de phase : T_c proportionnelle a J
# ======================================================================
cd "$(dirname "$0")/.." || exit 1
D=tests/tmp; rm -rf $D; mkdir -p $D
echec=0

entree() { # fichier materiau spins simulation dossier
  printf '&materiau %s /\n&spins %s /\n&simulation %s graine=2024 /\n&sorties dossier="%s" /\n' \
    "$2" "$3" "$4" "$5" > "$1"
}

lancer() { "$1" "$2" $3 > "$2.log" 2>&1 || { echo "  ECHEC d'execution : voir $2.log"; echec=1; return 1; }; }

echo "--- 1. Spins libres S = 3/2, D = 2 K, B = 5 T : ecart maximal a la solution exacte"
for mod in ising potts xy heisenberg; do
  d=$D/libre_$mod
  entree $d.nml "L=5 S_B=1.5 D_B=2.0" "modele='$mod' q_potts=3" \
    "T_min=2 T_max=40 n_T=77 H_max=5 n_H=1 n_therm=200 n_mesure=4000 n_ech=4" $d
  lancer ./perovskite $d.nml || continue
  # colonnes : T M//H (aimantation, bloc 1)  et  S (thermodynamique, blocs 0 et 1)
  awk '/^# index/{b=$3} /^#/||NF==0{next} b==1{print $1,$6}' $d/aimantation.dat > $d/m
  awk '/^# index/{b=$3} /^#/||NF==0{next} b==0{print $6}'    $d/thermodynamique.dat > $d/s0
  awk '/^# index/{b=$3} /^#/||NF==0{next} b==1{print $6}'    $d/thermodynamique.dat > $d/s1
  paste $d/m $d/s0 $d/s1 | awk -v mod=$mod '
    function etats(   i) {               # etats a un spin : c = projection/S, w = poids
      if (mod=="ising")  { n=4; for(i=1;i<=4;i++){c[i]=(-1.5+i-1)/1.5; w[i]=1} si=log(4) }
      if (mod=="potts")  { n=2; c[1]=1; w[1]=1; c[2]=-0.5; w[2]=2; si=log(3) }
      if (mod=="xy")     { n=2000; for(i=1;i<=n;i++){c[i]=cos(6.283185307*i/n); w[i]=1} si=log(4) }
      if (mod=="heisenberg") { n=2000; for(i=1;i<=n;i++){c[i]=-1+2*(i-0.5)/n; w[i]=1} si=log(4) }
      sw=0; for(i=1;i<=n;i++) sw+=w[i] }
    function exact(T,B,   i,y,d,z,a,b,x) {
      y=2*1.5*0.67171382*B/T; d=(mod=="potts")?0:2*1.5*1.5/T; z=0;a=0;b=0
      for(i=1;i<=n;i++){ x=y*c[i]+d*c[i]*c[i]; z+=w[i]*exp(x); a+=w[i]*c[i]*exp(x); b+=w[i]*x*exp(x) }
      M=3*a/z; S=8.314462618*(si+log(z/sw)-b/z) }
    function abs(x){return x<0?-x:x}
    BEGIN{etats()}
    { exact($1,5); e=abs($2-M); if(e>em)em=e; e=abs($4-S); if(e>es)es=e; s1=S
      exact($1,0); e=abs($3-S); if(e>e0)e0=e; e=abs(($3-$4)-(S-s1)); if(e>ed)ed=e }
    END{ ok=(em<0.03&&es<0.15&&e0<0.15&&ed<0.15)
      printf "  %-11s M : %.4f mu_B   S(B=0) : %.4f   S(B) : %.4f   dS_M : %.4f J/(mol.K)   %s\n", \
        mod, em, e0, es, ed, ok?"OK":"ECHEC"; exit !ok }' || echec=1
done

echo "--- 2. Cumulant de Binder au T_c de la litterature (J = 1 K, |S| = 1)"
binder() { # nom programme materiau spins Tc U4_attendu
  d=$D/binder_$1
  t2=$(awk "BEGIN{print 1.5*$5}")
  entree $d.nml "$3" "$4" "T_min=$5 T_max=$t2 n_T=6 n_H=0 n_therm=2000 n_mesure=15000 n_ech=4" $d
  lancer $2 $d.nml || return
  awk -v nom="$1" -v tc=$5 -v ref=$6 '/^#/||NF==0{next}
    {d=$8-ref; if(d<0)d=-d; ok=(d<0.04+3*$9)
     printf "  %-22s T_c = %.4f   U4 = %.4f +- %.4f   attendu %.4f   %s\n", nom, tc, $8, $9, ref, ok?"OK":"ECHEC"
     exit !ok}' $d/aimantation.dat || echec=1
}
binder cubique_Ising      ./perovskite "L=8 S_B=1 J_BB=1"      "modele='ising' ising_multi=.false." 4.5115 0.4655
binder cubique_XY         ./perovskite "L=8 S_B=1 J_BB=1"      "modele='xy'"                        2.2018 0.5856
binder cubique_Heisenberg ./perovskite "L=8 S_B=1 J_BB=1"      "modele='heisenberg'"                1.4430 0.6201
binder cubique_Potts_q2   ./perovskite "L=8 S_B=1 J_BB=2"      "modele='potts' q_potts=2"           4.5115 0.4655
binder diamant_Ising      ./spinelle   "L=4 S_A=1 J_AA=1"      "modele='ising' ising_multi=.false." 2.7046 0.4655
binder pyrochlore_Ising   ./spinelle   "L=4 S_B=1 S_Bp=1 J_BB=1 J_BBp=1 J_BpBp=1" "modele='ising' ising_multi=.false." 4.2139 0.4655

echo "--- 3. Champ coercitif quand T -> 0 (cubique simple, J = 1 K, S = 1)"
hyst() { # nom materiau spins hysteresis H_c_attendu tolerance
  d=$D/hyst_$1
  entree $d.nml "$2" "$3" "T_min=0.02 T_max=8 n_T=3 n_H=0 n_therm=1000 n_ech=4" $d
  printf '&hysteresis T_hyst=0.02 %s /\n' "$4" >> $d.nml
  lancer ./perovskite $d.nml hysteresis || return
  awk -v nom="$1" -v ref=$5 -v tol=$6 '/^#/||NF==0{next}
    {d=$2-ref; if(d<0)d=-d; ok=(d<tol)
     printf "  %-22s H_c = %.3f T   attendu %.3f +- %.2f   %s\n", nom, $2, ref, tol, ok?"OK":"ECHEC"
     exit !ok}' ${d}_hysteresis/coercitivite.dat || echec=1
}
# Ising : nucleation d'un spin parmi N=512 en n=200 MCS,
#   g mu_B B = 6J - (T/2) ln(N n)  ->  B = 4.380 T
hyst Ising_nucleation   "L=8 S_B=1 J_BB=1"       "modele='ising' ising_multi=.false." "B_max=6 n_B=241 n_therm_B=100 n_mesure_B=100" 4.380 0.10
# Heisenberg uniaxial : retournement coherent de Stoner-Wohlfarth,
#   g mu_B B = 2 D S  ->  B = 1.489 T
hyst Stoner_Wohlfarth   "L=6 S_B=1 J_BB=1 D_B=1" "modele='heisenberg'" "B_max=2 n_B=81 n_therm_B=500 n_mesure_B=500" 1.489 0.10

echo "--- 4. Diagramme de phase : T_c/J constant (cubique simple, Ising)"
d=$D/diag
entree $d.nml "L=6 S_B=1" "modele='ising' ising_multi=.false." "T_min=4 T_max=24 n_T=41 n_H=0 n_therm=500 n_mesure=4000 n_ech=4" $d
printf '&diagramme parametre="J_BB" p_min=2 p_max=4 n_p=3 /\n' >> $d.nml
lancer ./perovskite $d.nml diagramme && awk '/^#/||NF==0{next}
  {r=$2/$1; n++; printf "  J = %.1f K   T_c(L=6) = %.2f K   T_c/J = %.3f\n", $1, $2, r
   if(n==1||r<mi)mi=r; if(n==1||r>ma)ma=r}
  END{ok=(n==3 && ma/mi<1.05 && mi>4.2 && ma<4.8); print "  rapport constant a 5 % pres, proche de 4.51 : " (ok?"OK":"ECHEC"); exit !ok}' \
  ${d}_diagramme_J_BB/diagramme.dat || echec=1

echo
if [ $echec -eq 0 ]; then echo "Tous les tests sont passes."; rm -rf $D
else echo "Au moins un test a echoue (fichiers dans $D)."; exit 1; fi
