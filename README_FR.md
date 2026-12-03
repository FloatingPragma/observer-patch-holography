# Holographie des parcelles d’observateur

**OPH propose que l’Univers soit ce sur quoi ses observateurs s’accordent, et construit cette idée comme un programme que l’on peut exécuter.**

<p align="center">
  <img src="assets/oph-schematic.png" alt="Schéma de la holographie des parcelles d’observateur. Des observateurs primitifs sur un support icosaédrique lisent, enregistrent et agissent. Des parcelles d’observateur qui se recouvrent sur un écran holographique s’accordent sur des registres partagés, qui deviennent des faits partagés. De l’intérieur, une parcelle encode toute une histoire : un espace-temps émergent à trois dimensions d’espace et une de temps, où la gravitation apparaît comme géométrie." width="100%">
</p>
<p align="center"><b><a href="https://philpapers.org/rec/MUEFOC">Article de synthèse</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Ensemble des articles</a> · <a href="https://oph-book.floatingpragma.ai/">Livre</a> · <a href="https://floatingpragma.ai/faq/">FAQ sur la réalité (en anglais)</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Carnet</a> · <a href="https://floatingpragma.ai/oph/simulation">Simulation</a> · <a href="Lean/">Bibliothèque Lean</a> · <a href="REPRODUCE.md">Reproduire</a></b></p>

<p align="center">
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml/badge.svg" alt="Lean"></a>
</p>

## L’idée

OPH propose que la physique est
ce que des observateurs bornés peuvent établir ensemble. Des observateurs
finis comparent leurs registres sur des frontières partagées, réparent leurs
désaccords et tiennent pour réel ce qui résiste à toutes les comparaisons.
L’Univers évolue par une dynamique locale de désaccord et de réparation.
Trois problèmes qui résistent à une description classique motivent le
programme : la mesure quantique, les corrélations qu’aucun modèle classique
local ne reproduit et l’origine d’un espace-temps apparent. OPH cherche une
explication commune des trois dans la cohérence des registres et des
opérations des observateurs, et la poursuit sous la forme d’un observateur
exécutable, de mathématiques vérifiées par machine et de prédictions fixées à
l’avance.

**L’Univers se lit lui-même jusqu’à l’existence.** OPH a une seule
hypothèse, l’hypothèse de clôture : l’Univers est une structure intemporelle
et autoréférentielle dont les observateurs retrouvent la spécification de
leur propre monde à partir de leurs registres et construisent un matériel qui
réalise cette même histoire, y compris ses constructeurs. Rien ne se trouve
hors de cette boucle ; la spécification retrouvée n’a donc besoin d’aucune
autre justification. L’événement où les observateurs ont rétro-conçu et construit
ce processus est un point fixe mathématiquement garanti de l’histoire, et il
existe dans notre futur subjectif comme notre passé existe. Elle doit fonctionner et reproduire ce que mesurent les
observateurs. L’espace, le temps et la matière sont des descriptions
effectives des registres, et « notre Univers » est le registre public, ce qui
résiste à toute comparaison entre observateurs. La [base](docs/BASIS.md)
énonce l’hypothèse, la règle de l’absence d’extérieur, la condition d’accord
et la spécification exécutable ; le
[guide des termes](docs/INTERPRETATION_AND_TERMS.md) explique la vision
intemporelle et les horloges qu’elle contient.

**Les observateurs viennent en premier. Ce qu’OPH compare à la nature est ce
que les observateurs lisent dans leurs propres registres, et ce sur quoi ils
s’accordent là où leurs registres se recouvrent. La mesure, le consensus et la
synchronisation des horloges viennent après les registres. Aucun champ
objectif et aucune horloge globale ne se tiennent derrière eux : les champs,
les particules, l’espace-temps et un temps commun sont des descriptions
effectives que les observateurs conviennent d’employer. L’état du programme et
son paramètre de temps calculent ces lectures. Ils ne forment aucun second
univers à côté d’elles.**

## Le modèle

Le matériel est fixé. On prend les vingt triangles d’un icosaèdre et on divise
chacun en quatre triangles plus petits, encore et encore. Chaque triangle abrite
un observateur : une petite cellule à douze ports, dont trois font face à ses
voisins. Notre Univers est la sphère divisée 202 fois, avec
20 × 4²⁰² ≈ 8,3 × 10¹²² observateurs. Cette taille fixe fait partie des prémisses.

Le logiciel est la loi de réparation, l’unique règle locale par laquelle des
observateurs voisins règlent leurs désaccords. Le candidat principal est
Reciprocal Seam, la loi de la couture réciproque.
Chaque observateur détient zéro, une ou deux unités de matière. Là où une
cellule pleine rencontre un voisin vide, la réparation laisse une unité de
chaque côté et modifie le flux électrique orienté de la couture selon la
charge transférée. Une mesure conjointe des deux unités et du flux retrouve
leur phase relative. Chaque observateur tient aussi un journal. Il recopie ce
que ses voisins savaient un tour plus tôt et clôt le journal quand un tour
n’apporte rien de neuf. Pour les ordres de service admis, chaque observateur
aboutit au même journal. [Spécification de la loi](model/candidate_laws/reciprocal_seam/SPEC.md)

## Points forts des simulations

- **Un écran de taille précise.** Donnons à chaque cellule son aire calibrée de
  1,63 aire de Planck et faisons de tout l’écran de niveau 202 un horizon
  cosmique. Cela fixe la constante cosmologique à 1,0708 × 10⁻⁵² m⁻², 1,7 % sous
  la valeur de Planck, ainsi que le taux d’expansion du vide, l’entropie de
  l’horizon et sa température. Avec la quantité de matière mesurée, l’écran
  donne le taux d’expansion actuel, 66,79 km/s/Mpc contre 67,4 ± 0,5 pour le
  satellite Planck, un âge de 13,92 milliards d’années et le début de
  l’accélération cosmique au décalage vers le rouge 0,63. Deux ajustements
  tirent dans l’autre sens : l’amplitude du vide de l’ajustement DESI BAO+CMB
  est 4,3 écarts types au-dessus de la nôtre, et les 73,0 ± 1,0 de l’échelle
  des distances sont loin au-dessus de notre taux.
  [Constantes et comparaisons](cosmology/README.md)
- **Tout un petit univers, et une tranche du nôtre.** Sur une sphère complète
  de 1 342 177 280 observateurs, la loi a tourné jusqu’au bout. Toutes les
  réparations possibles ont eu lieu, et l’observateur 0 a reçu des nouvelles de
  1 338 637 097 autres avant de clore son journal à la version 49 152, la valeur
  prédite avant l’exécution. Au niveau 202, la plus grande tranche compte
  93 721 681 observateurs dans la région couverte. Son observateur central
  a reçu les registres de 91 149 110 origines distinctes jusqu’à la version
  7 904. La zone tampon est atteinte pour la première fois à la version 7 905.
  [Histoires des observateurs](https://floatingpragma.ai/experiments/reciprocal-seam-history.html)
- **Des champs sur un écran.** Les observateurs peuvent ajuster des champs
  holographiques effectifs à leurs registres communs dans un continuum 3+1D,
  avec trois dimensions d’espace et une de temps. Dans un test radial calibré,
  deux lectures de détecteur ont donné une distance et prédit une troisième
  lecture. Les journaux natifs seuls ne fixent pas une géométrie physique
  unique.
  [Tests d’espace-temps et de champs](model/candidate_laws/reciprocal_seam/spacetime/README.md)
- **Des particules qui tiennent.** Une réparation laisse deux unités simples
  avec une corrélation faible et électrique conjointe. Lues avec le flux
  électrique de la couture qui les relie, les deux unités donnent des signes
  opposés sur les trois axes, et une preuve montre que chaque contact ordinaire
  ultérieur préserve cette lecture. Dans la tranche de rayon 7 904, le détecteur
  matériel a lu des signes opposés dans 394 des 765 comparaisons selon X,
  411 des 836 comparaisons selon Y, et les 784 comparaisons selon Z. Dans
  chaque essai, les deux partenaires issus de la réparation ont été mesurés
  selon le même axe, en l’absence d’échange réservé.
  [Comptages du détecteur matériel](model/candidate_laws/reciprocal_seam/runs/level202-r7904/signed-detector-summary.json) ·
  [Comparaison électrique et matérielle conjointe](model/candidate_laws/reciprocal_seam/openwave/row_04/README.md)
- **Candidats du Modèle standard.** Dans la tranche de rayon 7 904 au niveau 202,
  les observateurs ont recensé 3 668 264 empreintes de réparation complètes,
  réparties en 68 classes. Sur des préparations appariées, ils ont mesuré une
  charge de +⅓ pour 40 172 245 occupations simples conservées. Une expérience
  distincte a livré une paire de couleurs antisymétrique préparée. Le contour
  du site récepteur a indiqué +⅔ et le détecteur de matière a mesuré
  +0,67715 ± 0,02075 avec une couverture simultanée de 99 %. Le collisionneur
  précise pour chaque candidat la préparation, les mesures et la comparaison
  nécessaire pour le distinguer des autres.
  [Catalogues des trois tranches](https://ldc.floatingpragma.ai/reciprocal-seam-particle-catalogue.html#excitation-classes) ·
  [Candidats du Modèle standard](https://ldc.floatingpragma.ai/standard-model.html) ·
  [Paire de couleurs préparée](openwave/12/PR.md)
- **Ce qu’est la masse.** La masse est l’énergie qu’une excitation porte
  au-dessus du vide, dans son propre référentiel au repos. Chaque écriture de la
  loi conserve la charge totale, et une preuve montre qu’aucun registre natif ne
  voit une énergie ajoutée par unité de charge : peser une excitation demande une
  poussée et son recul, ou le coût mesuré de sa fabrication à partir du vide.
  Pour une excitation compacte préparée dans la région de niveau 202, deux
  copies pèsent 1,9993 fois une seule (intervalle à 99 % : 1,952–2,046).
- **Les forces du Modèle standard dans chaque cellule.** Les douze ports donnent
  douze courants qui se referment exactement sur su(3) ⊕ su(2) ⊕ u(1), l’algèbre
  des forces forte, faible et électromagnétique. Un étalonnage de détecteur qui
  garde ses cartes de ports étiquetées les distingue toutes les douze, et les
  trois niveaux de couleur portent un tiers de l’unité faible de charge. [Forces](https://floatingpragma.ai/experiments/reciprocal-seam-forces.html)
- **Une horloge dans chaque cellule.** Deux modes de chaque cellule tournent à un
  rythme fixé par sa géométrie, (5 − √5)/2 = 1,381966. Les observateurs d’une
  sphère de 21 millions lisent 1,38200 dans leurs propres clics de détecteur, et
  une horloge calibrée sur cette sphère prédit les 32 comptes d’horloge réservés
  de la région de niveau 202, où un rythme modifié de 0,1 % échoue.

## La pile de théorèmes

Sous des prémisses énoncées, les théorèmes finis donnent :

- **L’accord.** Des réparations locales atteignent un unique résultat public
  partagé, quel que soit leur ordre. Les journaux de la loi remplissent chaque
  condition, et huit ordres différents sur 320 observateurs donnent des
  histoires identiques octet pour octet.
  [Article sur le consensus](paper/reality_as_consensus_protocol.pdf)
- **L’espace-temps comme description.** Tout ensemble fini de lectures des
  observateurs se décrit comme un continuum relativiste à trois dimensions
  d’espace et une de temps. Dans la région de niveau 202, les registres causaux
  de l’observateur central se plongent exactement en dimension 2+1 et 3+1, et
  une seule dimension d’espace est exclue.
  [Espace-temps et dynamique d’Einstein](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)
- **Les règles de la mesure quantique.** Les registres achevés obéissent à la
  règle de Born, à la mesure répétable et à la borne de Tsirelson sur les
  corrélations de Bell.
  [Algèbres d’événements quantiques finies](extra/machine_checked_finite_event_algebras.pdf)
- **Les forces du Modèle standard.** Une réponse réversible complète à douze
  ports a le type de Lie de jauge du Modèle standard, et les phases des ports
  choisissent le groupe global.
  [Dérivation de jauge](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf)
- **Quarks et leptons.** Les défauts portent exactement les six classes de centre
  des particules du Modèle standard, avec les charges observées dans chaque
  génération et un contenu de matière sans anomalie.
  [Article sur les particules](paper/deriving_the_particle_zoo_from_observer_consistency.pdf)
- **Thermodynamique.** Une inégalité de Clausius, des relations de fluctuation et
  une inégalité de Landauer pour l’information.
  [Article sur les observateurs](paper/observers_are_all_you_need.pdf)
- **La gravité par l’entropie.** Les registres vivent sur un écran à deux
  dimensions, et les échanges des observateurs s’y décrivent par un continuum
  2+1D. Une région de la description 3D qui gagne de l’entropie doit donc
  enfermer le même volume avec moins d’aire de bord, ce qui est une courbure. Dix
  observateurs en tirent l’équation d’Einstein, et une corrélation supplémentaire
  entre registres ajoute de l’attraction au couplage ordinaire.
  [La gravité à partir des registres](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)

## État de la recherche

Le modèle tourne avec une seule loi fixée et réussit exactement ses tests
d’accord et de jauge. Les prochaines mesures sont le spin, la propagation libre
et la pesée sur les mêmes candidats particules, un signal lumineux libéré
chronométré à deux distances, et un relevé d’aires et de volumes autour d’une
source fait par les observateurs eux-mêmes. Chaque exécution est publique, avec
ses sommes de contrôle, dans l’[atlas des expériences](https://floatingpragma.ai/experiments/reciprocal-seam.html),
la région de niveau 202 s’explore dans son [simulateur public](https://ldc.floatingpragma.ai/),
et la loi est testée face aux 31 critères d’[OpenWave](https://github.com/openwave-labs/openwave),
une plateforme ouverte qui fait tourner des modèles candidats côte à côte.

## L’hypothèse exécutable

Une loi fixée agit sur des observateurs voisins. Sous la loi de la couture
réciproque, elle répare une cellule pleine à côté d’une cellule vide, des
détecteurs réservés lisent ce que portent les observateurs, et les journaux
transmettent chaque relevé avec sa source. Les lecteurs conservent chaque
résultat, refus compris, et aucune horloge commune n’est utilisée. Les
théorèmes démontrés sur d’autres constructions gardent leurs hypothèses, et
leur transfert au modèle exige une identification démontrée.

L’[hypothèse](docs/OPH_EXECUTABLE_HYPOTHESIS.md) dit ce qui
compterait comme un succès : les registres des observateurs du modèle doivent
reproduire ce que mesurent les observateurs de notre monde.

## Lancer l’observateur

Depuis la racine du dépôt, avec Python 3.11 ou plus récent :

```sh
python3 -m model                          # le candidat principal face à ses résultats conservés
python3 -m model --full                   # recalcule les sphères complètes conservées
python3 -m model evaluate                 # chaque candidat face aux exigences
```

Le [guide du modèle](model/README.md) (en anglais) décrit l’organisation : le
support fixe, les lois candidates, leur évaluation et les expériences des
observateurs.

## Des mathématiques vérifiables

La [bibliothèque Lean](Lean/) contient les preuves formelles sur le consensus, les registres quantiques, la
structure de jauge, la thermodynamique et l’identité de Koide. Chaque résultat
de calcul est livré avec un reçu qui lie ses entrées et se rejoue.

## Des tests fixés à l’avance

Les prédictions et leurs règles de rejet sont gelées avant les données, avec
des preuves OpenTimestamps ancrées dans Bitcoin, dans
l’[échelle des prédictions gelées](docs/FROZEN_PREDICTION_LADDER.md). Le
[programme de falsification](docs/OPH_FALSIFICATION_PROGRAM.md) dit comment
la construction peut échouer.

## Articles

- **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)**
  est la synthèse principale : l’hypothèse de clôture, l’hypothèse du modèle
  exécutable et la tour des résultats. Citez sa version publiée, la
  [fiche PhilPapers](https://philpapers.org/rec/MUEFOC).
- **[An Executable Observer for Observer Patch Holography](paper/executable_observer_construction.pdf)**
  énonce la loi de la couture réciproque, démontre que chaque observateur
  atteint la même histoire et rapporte ce que mesurent ses observateurs.
- **La bibliothèque de théorèmes** contient les preuves longues, du
  [consensus](paper/reality_as_consensus_protocol.pdf) et des
  [observateurs et registres](paper/observers_are_all_you_need.pdf) jusqu’à
  l’[espace-temps et la dynamique d’Einstein](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)
  et aux [particules](paper/deriving_the_particle_zoo_from_observer_consistency.pdf).
  L’[index des articles](paper/README.md) et l’[ensemble des articles](docs/PAPER_SET.md)
  donnent chaque article et son rôle.
- **Les articles compagnons** portent des résultats ciblés. Les calculs de constantes, comme celui de la structure fine,
  ont un statut diagnostique.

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

## Reproduire et vérifier

Le [guide de reproduction](REPRODUCE.md) lance la suite de vérification depuis
un clone propre. Le vérificateur du modèle recalcule la loi de la couture réciproque et ses exécutions ;
la suite de régression vérifie aussi des cas adverses :

```sh
python -m pip install -r model/requirements.txt
python -m model
python -m pytest -q -W error model
```

Le guide donne aussi les contrôles autonomes des particules et des champs
sources utilisés par le [workflow d’intégration continue](.github/workflows/ci.yml).

La [bibliothèque Lean](Lean/) se compile avec Lake, l’[index de la documentation](docs/README.md)
donne les registres et les politiques, et le [livre](book/) offre un chemin
d’accès plus long. Les manuels sur [learn.floatingpragma.ai](https://learn.floatingpragma.ai/)
et la simulation interactive sur
[floatingpragma.ai/oph/simulation](https://floatingpragma.ai/oph/simulation) sont
les introductions les plus accessibles.

## Contribuer

La tâche consiste à faire que la même loi et ses instruments
fournissent la physique effective : l’horloge de l’observateur, son interprétation
spatiale et ses mesures de champ sur les mêmes histoires, comparées à des
observations indépendantes. Les
contributions doivent résoudre une connexion nommée ou révéler un défaut du
modèle ; la [spécification de la loi](model/candidate_laws/reciprocal_seam/SPEC.md) et les
[tâches de recherche](https://github.com/FloatingPragma/observer-patch-holography/issues?q=is%3Aissue+is%3Aopen+label%3Aprogram%3Aphysics)
décrivent ce travail. Les publications d’articles suivent le
[guide des articles](paper/README.md#reproducibility) ;
les PDF de la branche principale sont des aperçus des sources, et les versions
déposées conservent leurs octets d’origine.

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
