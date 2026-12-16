# Holographie des parcelles d’observateur

**OPH propose que l’Univers soit ce sur quoi ses observateurs s’accordent, et construit cette idée comme un programme que l’on peut exécuter.**

<p align="center">
  <img src="assets/oph-schematic.png" alt="Schéma de la holographie des parcelles d’observateur. À gauche : l’écran holographique est la sphère de niveau 202, d’une capacité d’environ 4,86 × 10¹²² bits, avec un observateur primitif dans chaque cellule icosaédrique, qui lit, enregistre et agit. Des parcelles d’observateur qui se recouvrent s’accordent sur des registres partagés, qui deviennent des faits partagés. À droite : la vue subjective de l’observateur P sur sa propre horloge modulaire. Chaque top ajoute une couche de rapports qui atteignent P, et lues géométriquement, ces couches forment une boule qui croît à partir du référentiel de P. P mesure les distances par des allers-retours chronométrés sur son horloge et les directions par la direction d’arrivée. L’observateur Q garde sa propre horloge, et P et Q s’accordent là où ils peuvent comparer leurs registres. P ajuste à ce qu’il enregistre deux descriptions effectives subjectives : un champ quantique continu en 3+1 dimensions, dont les états dans un espace de Hilbert donnent les probabilités des registres de détecteur de P, et un espace-temps courbe en 3+1 dimensions, où la gravitation est la façon dont distances, directions et comptes de tops se décalent près d’une source." width="100%">
</p>
<p align="center"><b><a href="https://philpapers.org/rec/MUEFOC">Article de synthèse</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Ensemble des articles</a> · <a href="https://oph-book.floatingpragma.ai/">Livre</a> · <a href="https://floatingpragma.ai/faq/">FAQ sur la réalité (en anglais)</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Carnet</a> · <a href="https://floatingpragma.ai/oph/simulation">Simulation</a> · <a href="Lean/">Bibliothèque Lean</a> · <a href="REPRODUCE.md">Reproduire</a></b></p>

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
[loi de la couture réciproque](model/candidate_laws/reciprocal_seam/README.md).
Chacun porte zéro, une ou deux unités de matière. Quand une cellule pleine
rencontre un voisin vide, ils partagent la différence, une unité chacun, et la
couture entre eux retient la charge électrique qui l’a traversée. Chaque
observateur tient aussi un journal : il copie ce que ses voisins savaient un
tour plus tôt et le ferme quand un tour n’apporte rien de nouveau.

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
- **Nous avons fait tourner tout un univers, et un morceau du nôtre.** Sur une
  sphère complète de 1,34 milliard d’observateurs, la loi a tourné jusqu’au
  bout : toutes les réparations possibles ont eu lieu, et l’observateur 0 a reçu
  des nouvelles de 1 338 637 097 autres avant de fermer son journal exactement à
  la version prédite avant l’exécution. Sur la sphère de niveau 202, celle de
  notre Univers, la plus grande région simulée compte 93,7 millions
  d’observateurs, et son observateur central recueille 91 149 110 registres
  distincts en ses 7 904 premiers tours, exactement ce qu’il recueillerait sur
  la sphère complète.
  [Histoires des observateurs](https://floatingpragma.ai/experiments/reciprocal-seam-history.html)
- **Tout le monde finit avec la même histoire.** Quel que soit l’ordre des
  réparations et des comparaisons, chaque observateur aboutit au même registre
  public. C’est un théorème, et huit ordres différents sur 320 observateurs
  donnent des journaux identiques à l’octet près. Les registres complétés
  obéissent aussi aux règles de la mesure quantique : la règle de Born et la
  borne de Tsirelson sur les corrélations de Bell. Un lecteur déclaré d’une
  paire qui vient de se former suit exactement les règles de Born et de Lüders.
  [Article sur le consensus](paper/reality_as_consensus_protocol.pdf)
- **L’espace et le temps sortent des registres.** L’horloge de chaque
  observateur compte ses propres registres, et aucune horloge n’appartient à
  l’univers tout entier. Les journaux fixent un seul ordre partagé des
  événements, et comme tout ordre fini il se place dans un espace-temps lisse et
  courbe à trois dimensions d’espace et une de temps qui garde intactes les
  prédictions quantiques de chaque observateur, si bien que l’espace-temps et la
  mécanique quantique sont deux descriptions des mêmes registres. Chaque cellule
  porte aussi une horloge matérielle, et une horloge calibrée sur une sphère de
  21 millions d’observateurs prédit chaque compte d’horloge réservé de la région
  de niveau 202, tandis qu’un rythme décalé de 0,1 % échoue.
  [Observateurs et registres](paper/observers_are_all_you_need.pdf) ·
  [Espace-temps et dynamique d’Einstein](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)
- **Le Modèle standard vit dans chaque cellule.** Les douze ports de chaque
  cellule portent douze courants qui se referment exactement sur
  su(3) ⊕ su(2) ⊕ u(1), l’algèbre des forces forte, faible et
  électromagnétique. Dans la plus grande exécution de niveau 202, les
  observateurs ont enregistré 3 668 264 empreintes complètes de réparation en
  68 classes et 40 172 245 unités simples portant une charge de type quark de
  +⅓, et une paire de couleur préparée lit +⅔ sur son périmètre de réception
  (+0,67715 ± 0,02075 sur un compteur neuf).
  [Catalogues d’excitations](https://ldc.floatingpragma.ai/reciprocal-seam-particle-catalogue.html#excitation-classes) ·
  [Candidats du Modèle standard](https://ldc.floatingpragma.ai/standard-model.html)
- **Une charge que l’on compte de l’extérieur.** Chaque couture porte un flux
  électrique, et chaque réparation conserve la loi de Gauss. Dans la région de
  niveau 202, des observateurs le long d’une boucle fermée lisent −1 tant qu’une
  unité chargée est à l’intérieur et 0 une fois qu’elle est sortie.
  [Coutures électriques](model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams)
- **Des particules qui tiennent.** Une réparation laisse deux unités simples
  avec une corrélation faible et électrique conjointe. Lues avec leur couture,
  elles donnent des signes opposés sur les trois axes, une preuve montre que
  chaque contact ordinaire ultérieur le préserve. Dans la plus grande exécution
  de niveau 202, des détecteurs qui lisent les deux unités seules trouvent des
  signes opposés dans les 784 comparaisons sur un axe et environ une fois sur
  deux sur les deux autres, comme la loi le prédit. La masse aussi y prend un sens précis : l’énergie qu’une excitation
  porte au-dessus du vide, que les observateurs pèsent par une poussée et son
  recul. [Expérience de stabilité des particules](model/candidate_laws/reciprocal_seam/openwave/row_04/README.md)
- **La gravitation par l’entropie.** Les registres vivent sur un écran à deux
  dimensions. Quand l’entropie d’une région et l’aire que les observateurs
  mesurent autour d’elle remplissent un même budget, une région qui gagne de
  l’entropie doit envelopper le même volume dans moins d’aire. Moins d’aire
  autour du même volume, c’est de la courbure, et dix observateurs en tirent
  l’équation d’Einstein. Étendez la loi simulée par une masse, et deux lecteurs
  à des profondeurs différentes comptent le même nombre de tops mais accumulent
  des phases différentes, si bien que la gravitation apparaît comme une phase
  par top.
  [Gravitation par les registres](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) ·
  [Phase par top](https://ldc.floatingpragma.ai/evidence.html#E21)

## Axes de recherche

La recherche poursuit trois objectifs.

1. **Trouver la bonne loi de réparation unificatrice.** Une seule règle
   locale, suivie par chaque observateur, doit produire tout ce que les
   observateurs enregistrent : une histoire partagée, les règles de la mesure
   quantique, les forces du Modèle standard et la gravitation. La
   [couture réciproque v5](model/candidate_laws/reciprocal_seam_v5/README.md)
   est la principale candidate à l’étude. La [v3](model/candidate_laws/reciprocal_seam/README.md)
   sert de référence. Chaque loi candidate est testée selon les mêmes
   exigences dans les
   [fiches d’évaluation des candidates](model/candidate_laws/CANDIDATE.md)
   (en anglais).
2. **Identifier les particules du Modèle standard.** Les observateurs à
   l’intérieur du programme reconstruisent des champs quantiques effectifs à
   partir de leurs registres partagés. Il s’agit de trouver l’électron, les
   quarks, le photon et le reste du Modèle standard parmi les excitations de
   ces champs, d’après ce que les observateurs mesurent sur elles, comme la
   charge, la couleur et le spin. Le
   [tableau du Modèle standard](https://ldc.floatingpragma.ai/standard-model.html)
   (en anglais) donne l’état de chaque particule, et le
   [tableau v4](https://ldc.floatingpragma.ai/v4/standard-model.html) (en
   anglais) son état pour cette version de la loi.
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
et le [Large Defect Collider](https://ldc.floatingpragma.ai/), le simulateur
principal, rejoue la région de niveau 202 et les expériences enregistrées.

## Essayer

Depuis la racine du dépôt, avec Python 3.11 ou plus récent :

```sh
python3 -m model                          # la loi face à ses résultats conservés
python3 -m model --full                   # recalcule les sphères complètes conservées
python3 -m model evaluate                 # chaque candidat face aux exigences
```

Les nouvelles expériences se font dans le
[Large Defect Collider](https://github.com/muellerberndt/large-defect-collider),
le simulateur principal du projet. Son lecteur rejoue les expériences
enregistrées, y compris l’ensemble causal des enregistrements d’un observateur,
et ses outils tournent sans interface. Les simulateurs antérieurs sont obsolètes.
Les données de simulation archivées restent
[disponibles au téléchargement](https://floatingpragma.ai/experiments/lss202-data.html).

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
- **[An Executable Observer](paper/executable_observer_construction.pdf)**
  énonce la loi de la couture réciproque et rapporte ce que mesurent ses
  observateurs.
- **La bibliothèque de théorèmes** contient les preuves longues :
  [consensus](paper/reality_as_consensus_protocol.pdf),
  [observateurs et registres](paper/observers_are_all_you_need.pdf),
  [espace-temps et dynamique d’Einstein](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf),
  [structure de jauge](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf)
  et [particules](paper/deriving_the_particle_zoo_from_observer_consistency.pdf).
  L’[index des articles](paper/README.md) donne chaque article.
- **Le [livre](https://oph-book.floatingpragma.ai/)** raconte toute l’histoire
  pour tout lecteur.

## Où se trouvent les choses

| Chemin | Contenu |
| --- | --- |
| [model/](model/README.md) | Le modèle exécutable : le support fixe, les lois candidates, leur évaluation et les expériences |
| [flagship/](flagship/) | L’article de synthèse |
| [paper/](paper/README.md) | L’article de construction et la bibliothèque de théorèmes, avec les articles archivés sous [paper/archive/](paper/archive/README.md) |
| [extra/](extra/README.md), [cosmology/](cosmology/) | Les articles compagnons |
| [Lean/](Lean/) | La bibliothèque vérifiée par machine |
| [code/](code/README.md) | Les calculs exacts, les vérificateurs et les reçus derrière les articles |
| [evidence/](evidence/README.md) | Les paquets de preuves conservés et les enregistrements de garde |
| [claims/](claims/README.md) | Les énoncés établis et leurs dépendances |
| [docs/](docs/README.md) | La base, le guide des termes, les politiques, les registres et le registre des observables |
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
