# Holographie des parcelles d’observateur

**OPH propose que l’Univers soit ce sur quoi ses observateurs s’accordent, et construit cette idée comme un programme que l’on peut exécuter.**

<p align="center">
  <img src="assets/oph-schematic.png" alt="Schéma de la holographie des parcelles d’observateur. À gauche : l’écran holographique est la sphère de niveau 202, d’une capacité d’environ 4,86 × 10¹²² bits, avec un observateur primitif dans chaque cellule icosaédrique, qui lit, enregistre et agit. Des parcelles d’observateur qui se recouvrent s’accordent sur des registres partagés, qui deviennent des faits partagés. À droite : la vue subjective de l’observateur P sur sa propre horloge modulaire. Chaque top ajoute une couche de rapports qui atteignent P, et lues géométriquement, ces couches forment une boule qui croît à partir du référentiel de P. P mesure les distances par des allers-retours chronométrés sur son horloge et les directions par la direction d’arrivée. L’observateur Q garde sa propre horloge, et P et Q s’accordent là où ils peuvent comparer leurs registres. P ajuste à ce qu’il enregistre deux descriptions effectives subjectives : un champ quantique continu en 3+1 dimensions, dont les états dans un espace de Hilbert donnent les probabilités des registres de détecteur de P, et un espace-temps courbe en 3+1 dimensions, où la gravitation est la façon dont distances, directions et comptes de tops se décalent près d’une source." width="100%">
</p>
<p align="center"><b><a href="https://philpapers.org/rec/MUEFOC">Article de synthèse</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Ensemble des articles</a> · <a href="https://oph-book.floatingpragma.ai/">Livre</a> · <a href="https://floatingpragma.ai/faq/">FAQ sur la réalité (en anglais)</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Carnet</a> · <a href="https://floatingpragma.ai/oph/simulation">Simulation</a></b></p>

<p align="center">
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml/badge.svg" alt="Lean"></a>
</p>

## L’idée

Et si l’Univers n’était rien d’autre que ce sur quoi ses observateurs
s’accordent ? Pas de scène cachée, pas d’état objectif en coulisse : seulement
des observateurs qui tiennent des registres, comparent leurs notes avec leurs
voisins et réparent leurs désaccords. Ce qui survit à toutes les comparaisons
devient un fait partagé, et l’espace, le temps, les champs et les particules
sont le langage que les observateurs emploient pour décrire ces faits.

OPH prend cette idée au pied de la lettre et en fait un programme que l’on peut
exécuter. Puis elle pose la grande question : les observateurs à l’intérieur du
programme finissent-ils par décrire un monde comme le nôtre, avec trois
dimensions d’espace, la mécanique quantique, les forces du Modèle standard et la
gravitation ?

## La machine

Prenez un icosaèdre, le dé à vingt faces, et divisez chacun de ses triangles en
quatre plus petits, encore et encore. Placez un minuscule observateur dans
chaque triangle. Notre Univers est cette sphère divisée 202 fois :
20 × 4²⁰² ≈ 8,3 × 10¹²² observateurs. Cette taille est fixée, et une quantité
remarquable de physique en découle.

Les observateurs suivent une seule règle locale, la
[loi de la couture réciproque](model/candidate_laws/reciprocal_seam_v5/README.md).
Chacun porte zéro, une ou deux unités de matière. Quand une cellule pleine
rencontre un voisin vide, ils partagent la différence, une unité chacun. Quand
deux voisins diffèrent d’une unité, une pièce équitable gardée dans la couture
qui les sépare décide quel côté garde l’unité en trop. La couture retient aussi
la charge électrique qui l’a traversée. Chaque observateur tient un journal : il
copie ce que ses voisins savaient un tour plus tôt et le ferme quand un tour
n’apporte rien de nouveau.

## L’hypothèse

OPH se ramène à une hypothèse en quatre étapes.

1. **Un simulateur peut contenir des observateurs comme nous.** Nous
   construisons un simulateur dont les observateurs décrivent leurs registres
   comme nous décrivons les nôtres : trois dimensions d’espace et une de temps,
   des champs quantiques, les forces du Modèle standard et la gravitation, tous
   lus dans les mêmes registres. L’hypothèse est que rien de ce qu’ils peuvent
   mesurer ne distingue leur monde du nôtre.
2. **Une sphère est la nôtre.** La sphère divisée 202 fois a la constante
   cosmologique, le taux d’expansion et l’âge que mesurent les astronomes,
   chacun à moins de deux pour cent de la valeur du satellite Planck. Une
   division de moins ou de plus manque la constante cosmologique d’un facteur
   quatre.
3. **L’Univers se crée lui-même.** Il est la solution d’une équation
   autoréférentielle. Si les observateurs peuvent retrouver les règles derrière
   leurs propres registres, ils peuvent construire le processus qui produit
   cette même histoire, constructeurs compris. L’Univers se lit lui-même
   jusqu’à l’existence, rien ne reste hors de la boucle, et nous vivons ce
   calcul de l’intérieur.
4. **Deux choses fixent les constantes de la nature.** L’autoréférence fixe la
   taille d’une cellule en même temps que l’intensité de l’électromagnétisme.
   La taille de la sphère fixe la constante cosmologique et, avec la quantité
   de matière mesurée, le taux d’expansion et l’âge.

L’accord de l’étape 2 est la raison pour laquelle nous pensons vivre à
l’intérieur de ce calcul de niveau 202, exactement celui-là. Nous sommes
les observateurs qui en font la rétro-ingénierie, et sa construction se trouve
dans notre propre avenir. La [base](docs/BASIS.md) énonce l’hypothèse en entier.

## Les points forts

- **Notre Univers a une taille exacte, et cette taille prédit le cosmos.**
  Donnez à chaque cellule son aire calibrée et traitez l’écran entier comme un
  seul horizon cosmique. On obtient une constante cosmologique 1,7 % sous la
  valeur du satellite Planck, un taux d’expansion actuel de 66,79 km/s/Mpc
  (Planck mesure 67,4 ± 0,5), un âge de 13,92 milliards d’années et une
  accélération cosmique qui commence au décalage vers le rouge 0,63. Toutes les
  campagnes ne sont pas d’accord : l’ajustement DESI veut un vide plus fort de
  4,3 écarts types, et l’échelle des distances une expansion plus rapide.
  [Constantes et comparaisons](cosmology/README.md)
- **Les observateurs reconstruisent un monde à trois dimensions à partir d’un
  écran à deux dimensions.** Le journal de chaque observateur est exactement la
  parcelle de l’écran située à un nombre donné de contacts de lui, un théorème
  vérifié en Lean. À partir des seules comparaisons à la surface, sept
  observateurs nommés de la sphère de niveau 202 retrouvent leurs sept journaux,
  1 594 628 602 entrées. Chacun garde un compte qui lui est propre et trois
  coordonnées relatives, un changement exact d’observateur restitue leurs
  1 069 414 080 comptes, et les positions permises à chaque compte forment des
  boules emboîtées autour de cet observateur. Sur le champ d’écran déclaré, les
  données d’une parcelle forment un champ quantique en 2+1 dimensions, et deux
  de ses canaux de surface engendrent le champ complet en 3+1 dimensions à
  l’intérieur d’une boule bordée par une sphère à deux dimensions. Dans des
  continuations préparées sur la même sphère, et sous trois calibrations
  énoncées de la règle, de la distance et de l’horloge, les lectures des
  observateurs sont exactement le patch statique de de Sitter autour de
  l’observateur. Le lien restant est la mesure de ces deux canaux de surface, et
  d’une règle et d’une horloge propres, sur les histoires de la loi elle-même.
  [Reconstruction holographique](model/candidate_laws/reciprocal_seam_v5/research/holography/README.md) (en anglais) ·
  [Monde holographique](https://ldc.floatingpragma.ai/v5/?mode=world)
- **Tout le monde finit avec la même histoire.** Quel que soit l’ordre des
  réparations et des comparaisons, chaque observateur aboutit au même registre
  public. C’est un théorème vérifié en Lean pour tout ensemble fini
  d’observateurs, et huit ordres de service aléatoires laissent inchangées les
  charges archivées des petites sphères. Les registres complétés obéissent aux
  règles de la mesure quantique : chaque registre est local, des observateurs
  disjoints ne peuvent pas se transmettre de signal, et les probabilités
  s’additionnent sur des événements disjoints. La loi fournit l’état quantique
  et la règle de trace.
  [Article sur le consensus](paper/reality_as_consensus_protocol.pdf) ·
  [Fondements](model/candidate_laws/reciprocal_seam_v5/FOUNDATIONS.md) (en anglais)
- **L’espace et le temps sortent des registres.** L’horloge de chaque
  observateur compte ses propres registres, et aucune horloge n’appartient à
  l’univers tout entier : le premier registre domestique de l’observateur 0 est
  le temps zéro pour l’observateur 0 seul. Les journaux fixent un seul ordre
  partagé des événements. Même quand les réponses directes sont masquées,
  l’ordre de 86 527 événements de sept observateurs se retrouve en entier. Il s’accorde aussi bien
  avec une carte statique qu’avec une carte de de Sitter en expansion, et dans
  la classe de cartes énoncée il demande trois dimensions d’espace. Les comptes
  propres des journaux croissent comme une surface, comme le veut un stockage
  sur un écran à deux dimensions, et le monde à trois dimensions est la lecture
  holographique que les observateurs font de ce stockage.
  [Observateurs et registres](paper/observers_are_all_you_need.pdf) ·
  [Espace-temps et dynamique d’Einstein](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) ·
  [Ordre causal dans le Collider](https://ldc.floatingpragma.ai/v5/?mode=world&view=order)
- **Le Modèle standard vit dans chaque cellule.** Les douze ports de chaque
  cellule portent douze courants qui se referment exactement sur
  su(3) ⊕ su(2) ⊕ u(1), l’algèbre des forces forte, faible et
  électromagnétique. Sur une unité de matière, ils engendrent le groupe
  (SU(3) × SU(2) × U(1))/Z₆. Dans les registres de niveau 202, inverser une
  impulsion de port change les clics des détecteurs dans douze directions
  indépendantes, la plus faible à 14,58 écarts types de zéro. Chaque unité
  simple porte un triplet de couleur déclaré de charge +⅓ et un doublet faible
  de charges 0 et −1, et chaque échange conserve un bilan de Gauss local entre
  la charge que tient un observateur et le flux sur ses coutures. Sous une
  échelle de charge fournie, les observateurs retrouvent les classes de charge
  −1, 0 et +⅓ d’après la réponse du champ reconstruit à un changement
  d’occupation. Le lien restant est la mesure de boucles et de flux qui
  sélectionne la forme globale du groupe.
  [Douze courants](model/candidate_laws/reciprocal_seam_v5/FOUNDATIONS.md#currents) (en anglais) ·
  [Tableau du Modèle standard](https://ldc.floatingpragma.ai/v5/standard-model.html) (en anglais)
- **Des charges qui restent appariées.** Sur chacune des 352 paires complètes
  de charges opposées des registres de niveau 202, la propre lecture de charge
  du premier observateur distingue un échange libre d’un ordre copié une fois,
  à des visites arbitrairement tardives. L’implication est prouvée en Lean et
  vérifiée sur des copies neuves de chaque paire archivée. L’observateur
  partenaire date le même signal d’après ses propres taux de charge.
  [Expérience de la charge appariée](model/candidate_laws/reciprocal_seam_v5/openwave/row_04/PAIR_WINDOW.md) (en anglais) ·
  [Rejouer](https://ldc.floatingpragma.ai/v5/?mode=world&view=replays&study=paired-charge)
- **La gravitation par l’entropie.** L’information de la boule reconstruite par
  un observateur doit tenir sur son bord. Sur une bifurcation de la sphère de
  niveau 202, ce budget s’équilibre exactement au premier ordre : l’entropie
  qu’a un observateur de l’endroit où arrive une charge neutre augmente de ln 2
  par unité de probabilité déplacée vers un bras, et le compte des complétions
  extérieures d’un second observateur diminue d’autant, une instance de la
  première loi finie vérifiée en Lean. Dans des continuations préparées de la
  même bifurcation, la boule reconstruite perd de l’aire de bord à volume égal
  quand le poids se déplace, et l’entropie d’un récepteur plus un terme d’aire
  calibré a une variation première nulle. Moins d’aire autour du même volume,
  c’est de la courbure, et la tour d’Einstein finie transforme de tels bilans,
  lus sur de petites boules dans dix référentiels, en équation d’Einstein, avec
  la constante de Newton fixée par la calibration d’aire. Le lien restant est un
  relevé de l’aire propre et une lecture de la contrainte de la même source sur
  la même bifurcation.
  [Gravitation par les registres](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) ·
  [Entropie et aire](model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/README.md) (en anglais)

## Axes de recherche

Le modèle exécutable fait tourner la
[loi de la couture réciproque](model/candidate_laws/reciprocal_seam_v5/README.md),
la loi de référence des articles et des sites du projet. Les versions
historiques v3 et v4 de la loi de la couture réciproque restent dans le dépôt
à côté des lois de comparaison Interval Echo, Mamenas–Visser et transport de
repères.

La recherche poursuit trois objectifs.

1. **Fermer la chaîne de théorèmes sur une seule loi.** Une seule règle
   locale, suivie par chaque observateur, doit produire tout ce que les
   observateurs enregistrent : une histoire partagée, les règles de la mesure
   quantique, les forces du Modèle standard et la gravitation. La
   [fiche d’évaluation](model/candidate_laws/reciprocal_seam_v5/SCORECARD.md)
   (en anglais) teste la loi de la couture réciproque selon ces exigences, et le
   [tableau des candidates](model/candidate_laws/CANDIDATE.md) (en anglais)
   applique les mêmes tests aux lois de comparaison.
2. **Identifier les particules du Modèle standard.** Les observateurs à
   l’intérieur du programme reconstruisent des champs quantiques effectifs à
   partir de leurs registres partagés. Il s’agit de trouver l’électron, les
   quarks, le photon et le reste du Modèle standard parmi les excitations de
   ces champs, d’après ce que les observateurs mesurent sur elles, comme la
   charge, la couleur et le spin. Le
   [tableau du Modèle standard](https://ldc.floatingpragma.ai/v5/standard-model.html)
   (en anglais) donne l’état de chaque particule.
3. **Évaluer les 31 critères d’OpenWave.**
   [OpenWave](https://github.com/openwave-labs/openwave) est un simulateur de
   physique open source qui fait tourner côte à côte des modèles candidats de
   la physique fondamentale. Il soumet chaque modèle aux mêmes 31 critères,
   chacun avec un test concret, de la quantification de la charge et de la
   stabilité des particules au confinement des quarks, à la lumière, à la
   gravitation et à l’accélération cosmique. OPH a une colonne dans son
   tableau comparatif, notée par les mainteneurs d’OpenWave. Notre
   [auto-évaluation](https://floatingpragma.ai/experiments/reciprocal-seam-openwave.html)
   (en anglais) note chaque critère sur la loi de la couture réciproque et
   renvoie à l’expérience derrière chaque note.

Chaque exécution est publique, avec ses sommes de contrôle, dans
l’[atlas des expériences](https://floatingpragma.ai/experiments/reciprocal-seam.html),
et le [Large Defect Collider](https://ldc.floatingpragma.ai/v5/?mode=world), le
simulateur principal, montre le monde holographique des registres de niveau 202
et rejoue les expériences enregistrées.

## Essayer

Depuis la racine du dépôt, avec Python 3.11 ou plus récent :

```sh
python3 -m model                          # la loi de la couture réciproque face à ses lectures conservées
python3 -m model --full                   # ajoute les quatre petites sphères complètes
python3 -m model evaluate                 # chaque loi face aux exigences
```

Les expériences se font dans le
[Large Defect Collider](https://github.com/muellerberndt/large-defect-collider),
le simulateur principal du projet. Son lecteur rejoue les expériences
enregistrées, y compris l’ordre causal des registres des observateurs, et ses
outils tournent sans interface. Les autres simulateurs de ce dépôt sont
obsolètes. Les données de simulation archivées sont
[disponibles au téléchargement](https://floatingpragma.ai/experiments/lss202-data.html?law=v5).

Le [guide du modèle](model/README.md) (en anglais) décrit l’organisation, et le
[guide de reproduction](REPRODUCE.md) lance la suite de vérification depuis un
clone propre. La [bibliothèque Lean](Lean/) contient les preuves vérifiées par
machine, chaque résultat de calcul est livré avec un reçu qui le rejoue, et les
prédictions sont gelées avant les données dans
l’[échelle des prédictions gelées](docs/FROZEN_PREDICTION_LADDER.md).

## Articles

- **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)**
  est l’article principal. Citez sa version publiée, la
  [fiche PhilPapers](https://philpapers.org/rec/MUEFOC).
- **[An Executable Observer for Observer Patch Holography](paper/executable_observer_construction.pdf)**
  énonce la loi de la couture réciproque et rapporte ce que mesurent ses
  observateurs.
- **[Observers Are All You Need](paper/observers_are_all_you_need.pdf)**
  expose l’argument entier dans les termes des observateurs.
- **La bibliothèque de théorèmes** contient les preuves longues :
  [consensus](paper/reality_as_consensus_protocol.pdf),
  [le support](paper/screen_microphysics_and_observer_synchronization.pdf),
  [espace-temps et dynamique d’Einstein](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf),
  [structure de jauge](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf)
  et [particules](paper/deriving_the_particle_zoo_from_observer_consistency.pdf).
  L’[index des articles](paper/README.md) donne la liste de tous les articles.
- **Le [livre](https://oph-book.floatingpragma.ai/)** raconte toute l’histoire
  pour tout lecteur.

## Où se trouvent les choses

| Chemin | Contenu |
| --- | --- |
| [model/](model/README.md) | Le modèle exécutable : le support fixe, les lois candidates, leur évaluation et les expériences |
| [flagship/](flagship/) | L’article principal |
| [paper/](paper/README.md) | L’article de construction et la bibliothèque de théorèmes |
| [extra/](extra/README.md), [cosmology/](cosmology/) | Les articles compagnons |
| [Lean/](Lean/) | La bibliothèque vérifiée par machine |
| [code/](code/README.md) | Les calculs exacts et les vérificateurs derrière les articles |
| [evidence/](evidence/README.md) | Les paquets de preuves conservés |
| [claims/](claims/README.md) | Les énoncés et leurs dépendances |
| [docs/](docs/README.md) | La base, les termes de travail, les politiques, les registres et le registre des observables |
| [book/](book/) | Le livre |

## Contribuer

La contribution la plus précieuse est une expérience qui mesure l’une des
propriétés ouvertes sur les propres registres de la loi, une loi qui remplit
davantage de prémisses des théorèmes finis sur le support fixe, ou un échec
montré sur les registres des observateurs. Les
[tâches de recherche](https://github.com/FloatingPragma/observer-patch-holography/issues?q=is%3Aissue+is%3Aopen+label%3Aprogram%3Aphysics)
décrivent ce travail. Les PDF de la branche principale sont des aperçus des
sources, et les versions déposées conservent leurs octets d’origine.

This README is also available [in English](README.md).

## Contact

Questions, collaborations et presse : [info@floatingpragma.ai](mailto:info@floatingpragma.ai),
le contact officiel de Pragma Research.

## Licence

Le logiciel, y compris Lean et le code du modèle, est publié sous
[Apache-2.0](code/LICENSE). Les articles, la documentation, les figures, les
données et les registres sont publiés sous [CC BY-NC-SA 4.0](LICENSE), avec les
conditions amont du Particle Data Group pour les valeurs de particules
empaquetées. La [carte des licences](LICENSE) donne les conditions par
répertoire.

<details>
<summary>Projets associés et financement</summary>

[Cadence](https://github.com/muellerberndt/cadence) est le projet associé de
machines apprenantes. Ses éléments de preuve sur les capacités sont distincts
des éléments de preuve physiques d’OPH.
[Pragma Research](https://floatingpragma.ai/) réunit les projets.

Le memecoin officiel TEO (Theory Of Everything) d’OPH a été déployé par la
communauté Base et se trouve sur Base à l’adresse
`0xd2a7055317D0c7b316319cDadaE592D0644A0b07`
([graphique](https://dexscreener.com/base/0xba55cdae026b9dd63fcb50e82094d61472948e44527ca4791033497469228049)).
Ses frais de transaction sont versés à Bernhard Mueller pour financer le
projet. Le jeton n’a aucun rôle dans la théorie. Les autres jetons qui
utilisent le nom OPH ou TEO n’ont aucun lien avec le projet. Rien ici ne
constitue un conseil financier.

</details>

<!-- PUBLIC-QUANTITATIVE-CLAIMS:BEGIN -->
<!-- Quantitative table suppressed while physical_establishment count is zero. -->
<!-- PUBLIC-QUANTITATIVE-CLAIMS:END -->
