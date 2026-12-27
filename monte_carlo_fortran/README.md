# Monte Carlo magnétique : spinelle ABB'X4 et pérovskite AA'BB'X3 (Fortran)

Deux programmes, quatre modèles de spin (Ising, Potts, XY, Heisenberg 3D), sites séparés.

## Utilisation

```sh
sudo apt install gfortran gnuplot      # une seule fois (Ubuntu/Debian)
make                                   # compile ./spinelle et ./perovskite
./spinelle   entrees/spinelle.nml                 # modèle lu dans le fichier
./perovskite entrees/perovskite.nml heisenberg    # ou imposé : ising, potts, xy, heisenberg
cd resultats_spinelle_ising && gnuplot tracer.gp  # figures PNG
```

Trois calculs possibles, dans `&calcul mode = '...'` ou en ligne de commande :

```sh
./spinelle entrees/spinelle.nml ising                # courbes en fonction de T (par défaut)
./spinelle entrees/spinelle.nml ising diagramme      # diagramme de phase
./spinelle entrees/spinelle.nml ising hysteresis     # cycles M(B)
```

Tout se règle dans `entrees/*.nml`, sans recompiler. **Les spins et les J fournis sont génériques** : ils donnent un ferrimagnétique avec compensation, mais ne décrivent aucun matériau réel.

Le calcul utilise un cœur par échantillon (`n_ech`). Avec les réglages fournis, compter environ 10 minutes en Ising et 20 minutes en Heisenberg sur 4 cœurs. En Ising, le diagramme demande environ 10 minutes et l'hystérésis 1 à 2 minutes.

## Structures

| | Spinelle ABB'X4 | Pérovskite AA'BB'X3 |
|---|---|---|
| Sites | A en 8a ; B et B' en 16d | A et A' en (0,0,0) ; B et B' en (½,½,½) |
| Composition | `x_Bp` = B' par formule (0 à 2) | `x_Ap`, `x_Bp` = fractions (0 à 1) |
| Ordre | `aleatoire`, `ordonne` (1:1) | `aleatoire`, `damier`, `couches` |
| Couplages | A-A, A-B, A-B', B-B, B-B', B'-B' | les mêmes pour les 4 sites, et B-B 2es voisins (`J2_*`) |

`S = 0` rend un site non magnétique. Double pérovskite A2BB'X6 : `x_Bp = 0.5` et `ordre_B = 'damier'`.

## Hamiltonien

    Ising, XY, Heisenberg : H = - Σ<ij> J_ij S_i·S_j - Σ D_i (S_i^axe)² - μ_B B Σ g_i S_i^axe
    Potts                 : H = - Σ<ij> J_ij S_i S_j δ(s_i,s_j) - μ_B B Σ g_i S_i (q δ(s_i,1) - 1)/(q - 1)

- Chaque paire est comptée **une seule fois** ; J > 0 ferromagnétique, J < 0 antiferromagnétique.
- J issus d'une somme double (i et j libres) : les multiplier par 2. J donnés pour des spins unitaires : les diviser par S_i·S_j.
- Ising : niveaux -S, -S+1, …, +S (Blume-Capel), ou ±S avec `ising_multi = .false.`
- Potts q = 2 avec J équivaut à Ising ±S avec J/2. Pour q ≥ 3 et J < 0, il n'y a pas d'antiparallélisme strict : l'état fondamental peut être dégénéré.
- XY et Heisenberg : spins classiques de longueur S.

## Diagramme de phase (`&diagramme`)

T_c et T_comp à B = 0 en fonction d'un paramètre numérique quelconque de `&materiau` : `J_AB`, `J_BBp`, `D_A`, `x_Bp`, `S_A`, `L`…

- `diagramme.dat` : T_c (pic de χ et pic de C), T_comp, |M| et ordre magnétique à `T_min`.
- `aimantation_p.dat` : aimantation totale et par site pour chaque valeur du paramètre.
- L'ordre à `T_min` se lit ainsi : `A:+ B:- B':-` = B et B' opposés à A ; `B':0` = B' désordonné.
- La plage `T_min`–`T_max` doit contenir T_c pour toutes les valeurs du paramètre.

## Hystérésis (`&hysteresis`)

Refroidissement sous +`B_max`, puis balayage +`B_max` → -`B_max` → +`B_max` à chaque température de `T_hyst`.

- `hysteresis.dat` : M et aimantation de chaque site sur les deux branches.
- `coercitivite.dat` : champ coercitif H_c (total et par site), rémanence M_r, aire du cycle, décalage.
- **H_c dépend de la vitesse de balayage** (`n_therm_B` + `n_mesure_B`), comme dans toute simulation Monte Carlo d'hystérésis. Il ne se compare pas directement à une mesure : ni domaines, ni défauts, ni temps réel.
- XY et Heisenberg : sans anisotropie (`D = 0`), H_c est quasi nul. Donner un `D_*` positif.
- Ferrimagnétique : les cycles peuvent être triples, avec un H_c total négatif. Se fier alors aux H_c par site.
- `> B_max` : le site ne se retourne pas, il faut augmenter `B_max`.

## Fichiers produits en mode température (`resultats_<systeme>_<modele>/`)

Un bloc par champ magnétique ; les colonnes sont décrites en tête de fichier.

| Fichier | Contenu |
|---|---|
| `resume.txt` | T_c, T_comp, moments par site, -ΔS_M max, RCP, RC |
| `aimantation.dat` | \|M\|, M signée, M parallèle au champ, cumulant de Binder |
| `aimantation_sites.dat` | aimantation de chaque site |
| `susceptibilite.dat` | χ totale, χ par site, 1/χ paramagnétique |
| `thermodynamique.dat` | énergie, chaleur spécifique, entropie S, enthalpie ΔH = H(T) - H(T_min) |
| `magnetocalorique.dat` | -ΔS_M (Maxwell et calcul direct), ΔT_ad |
| `isothermes.dat` | M(B), et M² et B/M pour le tracé d'Arrott |

## Méthode

- Bain thermique (Ising, Potts) ; Metropolis adaptatif et sur-relaxation (XY, Heisenberg). Recuit de `T_max` vers `T_min`.
- **M signée** : projection sur la direction du sous-réseau le mieux ordonné. T_comp est son changement de signe sous T_c.
- **T_c** : pic de C et pic de χ du sous-réseau de référence. Les deux diffèrent un peu en taille finie ; pour une valeur précise, croiser les cumulants de Binder de plusieurs `L`.
- **Entropie** : intégrée depuis T infinie, où elle est connue exactement. Absolue en Ising et Potts. En XY et Heisenberg classiques, elle est définie à une constante près et devient négative à basse température ; ΔS_M n'est pas affectée.
- **ΔS_M** : relation de Maxwell, comparée à S(T,0) - S(T,B). Si les deux s'écartent, augmenter `n_T`, `n_mesure`, `n_ech` ou `L`.
- **ΔT_ad** : résolution de S_tot(T+ΔT, B) = S_tot(T, 0), avec réseau de Debye (`theta_D`).
- **Sous champ** : échange de répliques entre champs et renversement global, pour rester à l'équilibre en traversant T_comp. `equilibre = .false.` donne la dynamique locale seule, avec états métastables.

## Validation

`make test` (environ 1 minute) compare à la solution exacte des spins libres sous champ, au champ de retournement attendu quand T → 0 (nucléation en Ising, Stoner-Wohlfarth en Heisenberg) et au cumulant de Binder attendu au T_c connu : cubique simple (Ising, XY, Heisenberg, Potts q = 2), diamant (sites A du spinelle) et pyrochlore (sites B, T_c = 4,21394 d'après [arXiv:1612.08312](https://arxiv.org/abs/1612.08312)).
