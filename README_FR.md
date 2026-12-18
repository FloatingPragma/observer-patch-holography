# Holographie des parcelles d’observateur

**OPH propose que l’Univers soit ce sur quoi ses observateurs s’accordent, et construit cette idée comme un programme que l’on peut exécuter.**

<p align="center">
  <img src="assets/oph-schematic.png" alt="Schéma de la holographie des parcelles d’observateur. À gauche : l’écran holographique est la sphère de niveau 202, d’aire A et d’une capacité d’environ 4,86 × 10¹²² bits, avec un observateur natif dans chaque cellule icosaédrique, l’échosaèdre, qui lit, enregistre et agit. La parcelle d’écran autour de l’observateur P est l’histoire de P, que P décrit comme son propre champ quantique en deux dimensions d’espace et une de temps, et l’observateur Q a sa propre parcelle et son propre champ. Là où les parcelles se recouvrent, les observateurs s’accordent sur des registres partagés, qui deviennent des faits partagés. À droite : la boule vue de l’intérieur que P reconstruit au fil des tops de sa propre horloge. La coquille k contient les rapports qui ont atteint P pour la première fois au top k, et deux canaux du champ de la parcelle ajoutent une troisième direction, si bien que les coquilles forment une boule qui croît à partir du référentiel de P. P mesure les distances par des allers-retours chronométrés sur son horloge et les directions par la direction d’arrivée. Le bord de la boule est l’horizon, qui est l’écran : la parcelle statique de de Sitter, avec Λ = 12π/A. Tout ce que contient la boule doit tenir sur l’aire de son horizon : là où de l’entropie entre à volume fixé, le bord paie en aire et les coquilles autour d’une source se contractent, et c’est la gravitation. L’observateur Q garde sa propre horloge, et P et Q s’accordent là où ils peuvent comparer leurs registres. P a deux descriptions effectives subjectives de ce qu’il enregistre : un champ quantique en 2+1 dimensions sur sa parcelle, un par observateur, dont la règle de Born donne les chances des registres de P, et un espace-temps de de Sitter à quatre dimensions reconstruit holographiquement, démontré pour une règle et une horloge données, avec la gravitation issue de la limite de surface et l’équation d’Einstein, démontrée dans dix référentiels." width="100%">
</p>
<p align="center"><b><a href="https://philpapers.org/rec/MUEFOC">Article de synthèse</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Ensemble des articles</a> · <a href="https://oph-book.floatingpragma.ai/">Livre</a> · <a href="https://floatingpragma.ai/faq/">FAQ sur la réalité (en anglais)</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Carnet</a> · <a href="https://ldc.floatingpragma.ai/">Collider</a></b></p>

<p align="center">
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml/badge.svg" alt="Lean"></a>
</p>

## Tout commence par le principe de clôture

Le principe de clôture est l’équation fondamentale d’OPH, une équation d’autoréférence :

<p align="center"><b>T(𝔘) = R(D(𝔘)) ≅ 𝔘</b></p>

Ici, 𝔘 est une histoire complète, tout ce qui s’y produit jamais, observateurs et
registres compris. D(𝔘) est la description de ses règles et de sa taille que les
observateurs de 𝔘 peuvent retrouver à partir de leurs propres registres, et R prend
cette description, fait construire la machine à l’intérieur de 𝔘 et la fait tourner.
Le signe ≅ dit que cette exécution et 𝔘 s’accordent sur tout ce que les observateurs
peuvent lire, et sur la façon dont ces lectures répondent à une intervention. De
façon informelle, l’équation dit : « Je m’explique moi-même. » Notre hypothèse :
tout ce qui peut rendre compte de sa propre existence de façon cohérente existe.
Toute description mathématique cohérente qui résout cette équation est un tel
univers. Il n’a besoin ni de dehors, ni de cause première, ni de personne pour le
lancer. Notre Univers se donne l’existence en se lisant. On peut le décrire comme
une boucle étrange mathématique hors du temps, ou comme le processus qui répond à
une seule question : à quoi ressemble un univers cohérent qui se crée lui-même ?

Pour se donner l’existence, l’Univers doit faire naître des observateurs qui font la
rétro-ingénierie de ses spécifications fondamentales, puis construisent le substrat
sur lequel il s’exécute. Tout ce que les habitants d’un univers peuvent retrouver par
rétro-ingénierie a donc le droit de faire partie de ses spécifications. OPH n’a pas à
démontrer que l’une d’elles est unique ou dérivée de premiers principes. Sa mission
est de démontrer trois choses sur une architecture simple qui exécute une seule règle
de réparation fixe.

1. **Aucune contradiction.** Son explication ne recèle aucune contradiction logique.
   La boucle se referme sur un point fixe construit explicitement et vérifié par
   machine, et une théorie qui a un modèle ne contient aucune contradiction.
2. **Entièrement close.** L’explication n’a besoin de rien hors d’elle-même. Chaque
   partie de la spécification est quelque chose que ses propres observateurs peuvent
   retrouver dans leurs registres, et chaque élément de la réalité physique a un
   correspondant dans la théorie, au sens
   qu’[Einstein, Podolsky et Rosen](https://doi.org/10.1103/PhysRev.47.777) ont
   donné au mot complet en 1935.
3. **Indiscernable dans chaque détail.** Pour les observateurs qui l’habitent,
   l’univers qu’elle crée doit être indiscernable du nôtre dans chaque détail. Chaque
   valeur qu’elle donne doit concorder avec la mesure, et les nouvelles prédictions
   sont [figées](docs/FROZEN_PREDICTION_LADDER.md) avant d’être testées.

OPH ne démontre donc aucune unicité. L’architecture du simulateur et sa taille sont
conçues pour qu’une seule règle fixe reproduise exactement notre Univers. La cellule
icosaédrique à douze ports est l’un de ces choix, et ses réponses fidèles forment
exactement l’algèbre des forces du Modèle standard. La taille de la sphère en est un
autre : divisée 202 fois, la sphère compte 20 × 4²⁰² ≈ 8,3 × 10¹²² cellules et
4,86 × 10¹²² bits, et l’univers holographique qui y émerge correspond au nôtre par la
taille, l’âge, la constante cosmologique et le taux d’expansion, avec un horizon à
17,7 milliards d’années-lumière, un âge de 13,92 milliards d’années avec la part de
matière mesurée (Planck : 13,8), une constante cosmologique 1,7 % sous la valeur de
Planck et un taux d’expansion de 66,79 km/s/Mpc (Planck : 67,4 ± 0,5). Le niveau 201
donne un univers deux fois plus petit et deux fois plus jeune, en expansion à
133,6 km/s/Mpc, et le niveau 203 un univers deux fois plus grand et deux fois plus
vieux, à 33,4 km/s/Mpc. De ces observations nous concluons que nous habitons la
sphère de niveau 202.

## Ce que revendique OPH

**OPH est un candidat à une théorie du tout qui part des observateurs.** Elle
commence par les registres que les observateurs tiennent et comparent, et non par une
scène d’espace et de temps. Ses arguments reposent sur la logique mathématique rigoureuse, les
théorèmes vérifiés par machine, la preuve par simulation et la complétude.

Partez du [principe de clôture](#tout-commence-par-le-principe-de-clôture) : tout ce
qui peut rendre compte de sa propre existence de façon cohérente existe. Les
observateurs de notre Univers font la rétro-ingénierie de son architecture
computationnelle : une sphère de cellules qui part d’un état aléatoire,
où chaque cellule exécute une seule règle de réparation locale fixe. Les
observateurs qui subsistent dans cette sphère partagent une seule histoire, leurs
registres obéissent aux règles de la théorie quantique, les forces entre eux forment
exactement l’algèbre du Modèle standard, su(3) ⊕ su(2) ⊕ u(1), et à partir d’une
surface à deux dimensions chacun d’eux reconstruit un espace à trois dimensions qui
croît comme l’espace de de Sitter. La gravitation est l’équilibre entre entropie et
aire sur le bord de chaque boule. La taille de la sphère fixe alors la constante
cosmologique à 1,7 % de la valeur mesurée, sans rien à ajuster. Chaque étape de
cette chaîne est un théorème ou une exécution que chacun peut refaire.

- **Logique mathématique rigoureuse.** Chaque étape, d’un écran holographique
  initialisé au hasard à des observateurs qui partagent un monde 3+1D avec
  gravitation, est un théorème dont les prémisses sont énoncées.
  [Ce que démontre OPH](#ce-que-démontre-oph) · [Les articles](paper/README.md)
- **Théorèmes vérifiés par machine.** Lean vérifie les preuves à chaque modification,
  sans admission et sans axiome de notre cru. [Bibliothèque Lean](Lean/README.md)
- **Preuve par simulation.** La famille Unison de lois de réparation est notre
  famille candidate principale. Son membre de référence, Unison Arc, stabilise de
  petites sphères par sa propre réparation, et ses observateurs reconstruisent un
  champ quantique en 2+1 dimensions à partir des registres qu’ils reçoivent. Une
  reconstruction de l’espace de de Sitter avec la gravité n’a été montrée que sous
  conditions. Chacun peut relancer les sphères.
  [À exécuter](#à-exécuter) · [Expériences](https://floatingpragma.ai/experiments/)
- **Complétude.** Une seule loi doit porter toute la chaîne, d’un écran
  holographique initialisé au hasard aux registres quantiques, aux forces du Modèle
  standard, aux excitations durables, à l’espace-temps partagé avec gravitation et
  à la constante cosmologique. Cette loi n’a pas été trouvée. Sa recherche est un
  travail en cours, et [la loi de référence](#ce-sur-quoi-nous-travaillons) montre
  quels maillons ses registres portent.

## Ce que démontre OPH

OPH démontre que des observateurs qui tiennent des registres et règlent leurs
désaccords partagent une seule histoire dont les chances obéissent à la théorie
quantique, et elle donne un chemin de ces registres à l’équation d’Einstein dont
chaque étape est un théorème. Chaque ligne nomme l’article qui démontre le
résultat et en énonce les prémisses, et renvoie aux fichiers Lean qui le
vérifient à chaque modification. La plupart de ces théorèmes valent pour toute
loi de réparation qui satisfait leurs prémisses. Les exécutions de la loi de
référence déchargent certaines de ces prémisses sur ses propres registres, comme
le montre [Ce sur quoi nous travaillons](#ce-sur-quoi-nous-travaillons).

**Une seule histoire pour de nombreux observateurs**

| Résultat | Article | Lean |
| --- | --- | --- |
| Quel que soit l’ordre des réparations, toute exécution complète aboutit au même état convenu. | [Article sur le consensus](paper/reality_as_consensus_protocol.pdf), théorème 4.1 | [AbstractRewriting](Lean/ObserverPatchHolography/AbstractRewriting.lean) |
| Après *k* tours, un journal contient exactement les cellules situées à *k* contacts au plus. Les nouvelles avancent d’un contact par tour, et ce bord est le cône de lumière. | Article sur le consensus, théorème 7.1 | [ObserverReceiptShells](Lean/Geometry/ObserverReceiptShells.lean) |
| En *n* étapes, rien de plus éloigné que *n* contacts ne peut changer ce que contient une cellule, et aucune action en un lieu n’envoie de signal à un autre. | Article sur le consensus, théorème 7.4 et proposition 7.5 | [DependencyCone](Lean/ObserverPatchHolography/Locality/DependencyCone.lean), [NoSignalling](Lean/ObserverPatchHolography/Locality/NoSignalling.lean) |
| Des observateurs qui mettent leurs journaux en commun forment un seul observateur. | Article sur le consensus, corollaire 7.2 | [PatchObserver](Lean/Geometry/PatchObserver.lean) |
| Des histoires séparées s’assemblent en un seul ordre de cause à effet exactement quand aucune chaîne de lectures ne revient à son point de départ, et l’ordre partagé est le plus petit. | Article sur le consensus, théorème 8.2 | [ObserverProtocol](Lean/EventAlgebra/ObserverProtocol.lean) |

**La théorie quantique dans les registres**

| Résultat | Article | Lean |
| --- | --- | --- |
| Des chances qui s’additionnent sur des registres séparés suivent la règle de Born, Tr(ρE), pour exactement un état ρ. | [Article sur les algèbres d’événements](extra/machine_checked_finite_event_algebras.pdf), théorèmes 2.2 et 2.4 | [FiniteBuschGleason](Lean/EventAlgebra/FiniteBuschGleason.lean), [OperationalBornBridge](Lean/EventAlgebra/OperationalBornBridge.lean) |
| La seule mise à jour qui laisse inchangé tout état certain d’un résultat est la règle de Lüders. | Article sur les algèbres d’événements, théorème 3.3 | [InstrumentSelectionByCertainStates](Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean) |
| Les corrélations entre deux pièces atteignent la borne quantique 2√2, des carnets de registres qui commutent s’arrêtent à 2, et aucune opération dans une pièce ne change ce que voit l’autre. | Article sur les algèbres d’événements, théorèmes 6.1 à 6.4 | [Tsirelson](Lean/EventAlgebra/Tsirelson.lean), [TsirelsonSaturation](Lean/EventAlgebra/TsirelsonSaturation.lean), [ProductSplitSeparability](Lean/EventAlgebra/ProductSplitSeparability.lean), [SlotLocalitySurface](Lean/EventAlgebra/SlotLocalitySurface.lean) |
| Sur un écran calme où chaque contact est inscrit, les lectures d’une parcelle convergent vers celles d’un champ en deux dimensions d’espace et une de temps. | [Article sur l’espace-temps](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf), théorème 4.4 ; [article sur l’écran](paper/screen_microphysics_and_observer_synchronization.pdf), théorème 7.2 | [AreaWeightedFaceStep](Lean/Screen/AreaWeightedFaceStep.lean), [FaceStepCone](Lean/Screen/FaceStepCone.lean) |

**Forces et matière**

| Résultat | Article | Lean |
| --- | --- | --- |
| Douze ports qui répondent fidèlement et tournent avec la cellule donnent exactement l’algèbre u(1) ⊕ su(2) ⊕ su(3) des forces électromagnétique, faible et forte. | [Article sur la jauge](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf), théorème 4.2 | [A5OPH](Lean/Screen/A5OPH.lean), [A5Commutant](Lean/Screen/A5Commutant.lean) |
| Les impulsions aux ports engendrent le groupe S(U(3) × U(2)) = (SU(3) × SU(2) × U(1))/Z₆, et tout motif neutre en couleur porte une charge entière. | Article sur la jauge, proposition 6.1 et théorème 6.2 | [Z6Descent](Lean/Screen/Z6Descent.lean) |
| L’absence d’anomalie choisit une génération parmi les motifs d’une cellule et fixe ses hypercharges à un facteur commun près. | Article sur la jauge, proposition 8.2 et théorème 8.3 | [ExteriorSelection](Lean/Screen/ExteriorSelection.lean) |
| Une réparation stricte retire ensemble une cellule vide et une cellule double, de sorte qu’un excès d’une sorte n’est jamais retiré. | Article sur l’écran, proposition 3.4 et corollaire 3.5 | [DirectedSeamRepair](Lean/ObserverPatchHolography/DirectedSeamRepair.lean) |

**Espace et temps**

| Résultat | Article | Lean |
| --- | --- | --- |
| La réparation sur la cellule à douze ports laisse trois directions lentes, et l’ordre des événements enregistrés demande au moins trois dimensions d’espace. | Article sur l’écran, théorème 9.11 ; article sur l’espace-temps, proposition 3.3 | [PortGramRepairBand](Lean/Screen/PortGramRepairBand.lean) |
| Un événement en précède un autre exactement quand son journal est contenu dans celui de l’autre. Compter les événements enregistrés mesure le quadrivolume, et les horloges qui comptent les événements lisent le temps propre. | Article sur l’espace-temps, théorèmes 3.4 et 3.9, proposition 3.6 | [SourceNetLayeredOrder](Lean/Geometry/SourceNetLayeredOrder.lean), [FlatDiamondNormalization](Lean/Geometry/FlatDiamondNormalization.lean), [SourceCountClock](Lean/Time/SourceCountClock.lean) |
| Les soixante rotations de la cellule et les poussées le long d’une direction choisissent le cône de lumière, et les transformations du ciel qui conservent les cercles agissent comme le groupe de Lorentz. | Article sur l’espace-temps, théorème 3.11 et proposition 3.12 | [CelestialSoldering](Lean/Geometry/CelestialSoldering.lean) |
| Deux descriptions qui s’accordent sur les événements qu’un observateur peut relier et sur l’horloge de chaque observateur ont une seule métrique. | Article sur l’espace-temps, théorème 3.13 | preuve dans l’article |
| Le champ sur une parcelle et sa pente fournissent une troisième direction, et ensemble ils contiennent tout le champ de la boule autour de l’observateur. L’un des deux seul n’y suffit pas. | Article sur l’espace-temps, théorèmes 4.7 et 4.8 | preuve dans l’article |
| Avec une règle et une horloge, la boule de l’observateur est la parcelle statique de l’espace de de Sitter, et trois relevés au repos la fixent parmi toutes les métriques rondes au repos. | Article sur l’espace-temps, théorèmes 5.6 et 5.8 | [ObservedSphere](Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean) |
| Avec l’écran pour horizon, son aire fixe le vide, Λ = 12π/A, et un écran au nombre fixe de cellules donne w = −1 à toute époque. | [Article sur le vide](cosmology/oph_cosmological_vacuum_and_structure_formation.pdf), théorèmes 6.1 et 6.3 | [ObservedSphere](Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean), [FixedCapacityWLaw](Lean/ObserverPatchHolography/EinsteinBranch/FixedCapacityWLaw.lean) |

**Gravitation**

| Résultat | Article | Lean |
| --- | --- | --- |
| Quand l’entropie d’une boule et l’aire de son bord remplissent un même budget à volume fixé, leurs premières variations se compensent, de sorte qu’une boule qui gagne de l’entropie a moins d’aire de bord. | Article sur l’espace-temps, théorèmes 7.1 et 7.2 | [Entropy](Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean), [NestedVolumes](Lean/ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean), [StationarityReadout](Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) |
| Dix observateurs en mouvements différents qui passent par un même événement et dont les petites boules sont pleines obtiennent l’équation d’Einstein avec des erreurs énoncées, et le même bilan sur des rayons de lumière dans neuf directions la donne aussi. | Article sur l’espace-temps, théorèmes 8.4, 8.7 et 9.1 | [QuantitativeSmallBall](Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean), [SmallBall](Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean), [Tensor](Lean/ObserverPatchHolography/EinsteinBranch/Tensor.lean) |
| Là où l’équation d’Einstein vaut, les corps lâchés tombent vers l’énergie, les horloges proches d’une source retardent, les échos reviennent en retard et la lumière dévie de 4GM/(c²b). | Article sur l’espace-temps, propositions 10.2 et 10.3 | [StaticMassFlux](Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean) |
| Quand un bord plein compte tous les registres et qu’un inventaire de la matière lumineuse n’en compte qu’une partie, la partie omise entre dans l’équation d’Einstein comme une source d’intensité ordinaire : une gravité supplémentaire sans particule ajoutée. | Article sur l’espace-temps, corollaire 10.6 ; [article sur la matière noire](cosmology/oph_dark_matter_paper.pdf), théorème 5.3 | [SharedRecordGravity](Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean), [DarkSector](Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean) |

**Le couplage électromagnétique**

| Résultat | Article | Lean |
| --- | --- | --- |
| Pour chaque application déclarée vers le couplage électromagnétique, la cohérence avec soi-même a exactement un point fixe, et ce point fixe détermine l’aire d’une cellule. | [Article sur la constante de structure fine](extra/fine_structure_constant_derivation.pdf), théorème 3 | preuve dans l’article |

### Là où le dossier est plus faible

- **La loi finale.** La loi qui unifie la théorie et décharge toutes les prémisses
  n’a pas été trouvée. La loi de référence donne la description par un champ et une
  lecture de de Sitter conditionnelle. Les forces, le spectre des particules et la
  gravitation n’ont pas été lus sur ses registres.
- **Écarts avec les ajustements ΛCDM.** La constante cosmologique sort 1,7 % sous la
  valeur du satellite Planck. L’ajustement de DESI veut un vide plus fort de 4,3 écarts
  types, et l’échelle des distances une expansion plus rapide que nos 66,79 km/s/Mpc.
- **Preuves conditionnelles.** L’espace de de Sitter est démontré pour une règle et
  une horloge données. Sur la loi de référence, cinq allers-retours enregistrés
  suivent une loi d’écho de de Sitter sur l’horloge logarithmique de l’observateur,
  et une durée de trajet constante les décrit aussi bien : les registres laissent
  l’horloge ouverte. L’équation d’Einstein découle par théorème de l’équilibre entre
  entropie et aire sur de petites boules vues dans dix référentiels ; cet équilibre
  n’a pas été lu sur les registres de la loi de référence.
- **Le spectre des particules.** Parmi les registres de la loi de référence, nous ne
  détectons pas le spectre de particules mesuré. Quelles excitations seraient
  l’électron, les quarks et le photon, et quelles boucles et quels flux sélectionnent
  la forme globale du groupe de jauge, reste ouvert. Le
  [tableau des prémisses](model/candidate_laws/unison/round_screen/README.md#what-the-premises-support)
  donne chaque lien avec son état.

## L’histoire

Et si l’Univers était simplement ce sur quoi ses observateurs s’accordent ? Pas
de scène cachée, pas d’état objectif en coulisse : seulement des observateurs qui
tiennent des registres, comparent leurs notes avec leurs voisins et corrigent
leurs désaccords. Ce qui survit à toutes les comparaisons est un fait partagé, et
l’espace, le temps, les champs et les particules sont le langage dans lequel les
observateurs décrivent ces faits.

Debout dans un champ, on voit une Terre plate. C’est la vue naturelle depuis le
sol, et une carte plate suffit pour traverser la ville à pied. Elle crée aussi des
énigmes : les navires disparaissent par la coque d’abord, et midi sonne à des
heures différentes selon les villes. Vue de l’orbite, chaque énigme a une raison
simple. La physique porte une image du même genre : l’espace et le temps viennent
d’abord, comme une scène, et le monde a un seul état, que quelqu’un l’enregistre ou
non. Les énigmes célèbres de la physique viennent de cette image. Retournez-la, les
observateurs et leurs registres d’abord, et chaque énigme ci-dessous reçoit une
raison simple, et cette raison est un théorème ou une exécution. La relativité
générale et la théorie quantique des champs restent justes, comme les descriptions
que les observateurs font de leurs registres.

OPH fait de cette idée un programme que l’on peut exécuter. L’histoire entière
tient en cinq parties.

<p align="center">
  <img src="assets/oph-argument.png" alt="L’argument en huit images. Deux cellules comparent leurs charges et les égalisent. Tout ordre de travail laisse une seule réponse. Un journal qui a reçu k tours de nouvelles est une boule. Chaque cellule donne les mêmes douze réponses. La parcelle se lit comme un champ lisse. La parcelle contient une troisième direction. Tous les observateurs partagent un même ordre des événements. Une frontière pleine qui reçoit davantage d’entropie signifie un espace courbe.">
</p>

### 1. La machine : la couche 1 calcule les lois

Prenez un icosaèdre, le dé à vingt faces, et divisez chaque triangle en quatre,
encore et encore. Chaque triangle abrite un *observateur natif*, un
**échosaèdre** : une cellule icosaédrique à douze ports, dont trois mènent à ses
voisins. Les observateurs natifs ne sont pas conscients et ne pensent pas. Chacun
exécute une seule règle de réparation, toujours la même. La règle de référence est
la **[loi Unison Arc](model/candidate_laws/unison/round_screen/README.md)**, membre
de référence de la famille Unison de lois de réparation, notre famille candidate
principale. Elle ne décharge pas toutes les prémisses de la théorie, et la loi qui le fait n’a pas été
trouvée ; sa recherche est un travail en cours.

Chaque cellule contient zéro, une ou deux unités, et chaque coin de l’écran porte
une petite mémoire que partagent les cellules qui l’entourent. Sur chaque couture,
les deux cellules voisines prennent deux lectures bruitées de la même différence
dans cette mémoire. Elles égalisent leurs unités, et quand il reste une unité
impaire, la cellule à la lecture la plus haute la garde. L’écart entre les deux
lectures n’est que du bruit, si bien que chaque attribution est un pile ou face
équitable, tandis que leur moyenne mesure la mémoire. L’unité qui se déplace donne
une impulsion à la mémoire : les comparaisons qui répartissent les unités portent
aussi des ondes à travers l’écran. Chaque cellule écrit une version de son journal
par tour, y ajoute ce que ses voisines savaient un tour plus tôt, et scelle le
journal une fois les dernières nouvelles arrivées.

C’est là tout le programme. La sphère part de tirages aléatoires,
c’est-à-dire de rien, et les cellules réparent jusqu’à ce qu’il ne reste plus de
cellule vide et de cellule pleine à la fois. Ce que leurs réparations laissent
debout, ce sont les lois de la physique.

- **Une seule histoire, et aucun véritable état de repos.** Quel que soit l’ordre
  dans lequel les voisins comparent leurs notes, il en sort la même histoire
  partagée, vérifié en Lean pour tout réseau fini. Aucun registre ne porte donc
  d’horaire maître, et avec le seul cône de lumière rond que laissent les rotations
  d’une cellule, rien ne marque qui est vraiment au repos.
  Sur chaque sphère stabilisée de la loi de référence, la première et la dernière
  cellule reconstruisent la même histoire à partir des versions reçues.
  [Article sur le consensus, théorèmes 4.1 et 7.3](paper/reality_as_consensus_protocol.pdf) ·
  [Article sur l’espace-temps, théorème 3.11](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)
- **Les forces du Modèle standard.** Douze ports qui répondent fidèlement et
  tournent avec la cellule ne laissent qu’une seule algèbre de forces,
  su(3) ⊕ su(2) ⊕ u(1) : forte, faible et électromagnétique. Les douze ports font
  partie de l’architecture de la cellule. Dans la loi de référence, l’horloge de
  chaque cellule tourne sur ce code, et chaque unité qui se déplace la fait tourner.
  Chaque registre sort identique à celui d’une simple horloge à deux niveaux, et
  aucun champ de jauge ne circule entre les cellules : les forces ne laissent aucune
  trace dans ce que ses observateurs enregistrent.
  [Article sur la jauge](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) ·
  [Ports](model/candidate_laws/unison/ports/README.md)
- **Un seul résultat, et rien ne s’effondre.** Une mesure a un seul résultat parce
  qu’elle écrit un registre. Avant cela, un observateur tient des attentes, et des
  chances qui s’additionnent sur des registres séparés suivent la règle de Born,
  changent selon la règle de Lüders quand un registre est appris et ne portent aucun
  signal vers des observateurs éloignés, comme l’ont trouvé Gleason, Busch et
  Lüders. L’état quantique est la comptabilité d’un lecteur, et rien de physique ne
  saute.
  [Article sur les algèbres d’événements, théorèmes 2.4, 3.2 et 6.4](extra/machine_checked_finite_event_algebras.pdf) ·
  [Lean](Lean/EventAlgebra/OperationalBornBridge.lean)
- **Les particules sont ce que la réparation ne peut pas effacer.** La réparation
  annule les cellules vides et pleines par paires. Là où l’une des deux sortes est en
  excès, l’excès reste : la réparation ne peut pas l’effacer. Quels motifs
  enregistrés par les observateurs seraient l’électron, les quarks et le photon
  reste ouvert.
  [Article sur les particules](paper/deriving_the_particle_zoo_from_observer_consistency.pdf)

### 2. Une parcelle de la surface est une histoire

Les nouvelles avancent d’un contact par tour. Après *k* tours, un journal contient
exactement les cellules situées à *k* contacts au plus : une parcelle de la sphère
stabilisée. Son bord avance d’un contact par tour, quelles que soient les nouvelles,
et ce bord est le cône de lumière : voilà pourquoi rien ne dépasse la lumière
([article sur le consensus, théorème 7.1](paper/reality_as_consensus_protocol.pdf),
[Lean](Lean/Geometry/PatchObserver.lean)). L’histoire d’un observateur est donc écrite sur la parcelle de surface qui
l’entoure, et sur un écran fin cette histoire se lit comme un champ quantique en
deux dimensions d’espace et une de temps.

- **Un champ lu dans les registres.** Sur une sphère stabilisée de 1 280 cellules,
  une impulsion enregistrée entre par un coin. La première cellule reçoit les
  lectures de vitesse de chaque coin dans les versions qui lui parviennent. Quelques
  cosinus ajustés sur ses 64 premières écritures prédisent le signal de toute la
  sphère sur les 156 suivantes à 0,027 % près. Sur les histoires les plus longues
  parmi vingt sphères stabilisées, les fréquences ajustées aux lectures de vitesse et
  d’ancrage concordent et prédisent les écritures réservées, et aucune ne passe après
  un mélange enregistré.
  [Vingt sphères stabilisées](https://floatingpragma.ai/experiments/lss202-data.html) ·
  [Spectres](model/candidate_laws/unison/round_screen/spectra/README.md)
- **Un calcul sur la loi.** Sur 96 écritures calmes, les probabilités exactes de
  1 152 lectures enregistrées diffèrent d’au plus 0,00645 de celles de mesures sur un
  champ quantique en 2+1 dimensions sur l’écran rond. Une description gaussienne
  classique rend compte des mêmes lectures.
  [Calcul du champ](model/candidate_laws/unison/round_screen/FIELD.md)

### 3. Les parcelles composent un seul espace-temps partagé, avec gravitation

La surface contient plus qu’une surface. Deux canaux du champ sur une parcelle
engendrent une troisième direction, si bien que chaque observateur reconstruit une
boule d’espace autour de lui. Là où les parcelles se recouvrent, les
reconstructions s’accordent, et les observateurs partagent un même ordre des
événements : un seul espace-temps à quatre dimensions, qu’ils vivent ensemble.

- **Trois dimensions à partir de deux.** La valeur du champ sur une parcelle et sa
  pente à travers la parcelle sont deux canaux, et ensemble ils portent une
  troisième direction. Sur la loi de référence, les deux canaux du champ rond donnent
  un prolongement conditionnel en 3+1 dimensions : il suppose un champ gaussien
  calme, sa profondeur est une prédiction, et les puissances mesurées des canaux
  sont bruitées.
  [Article sur l’espace-temps](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) ·
  [Décodeur conditionnel](model/candidate_laws/unison/round_screen/BULK.md)
- **Un seul ordre des causes et des effets.** Des observateurs peuvent être en
  désaccord sur ce qui s’est passé au même moment, et tous s’accordent sur ce qui a
  causé quoi. Une cause est un registre qui a été lu, et les registres sont comparés
  jusqu’à ce qu’ils s’accordent : chaque observateur finit avec le même ordre des
  événements, et la simultanéité est un choix de carte. Lamport a vu cet ordre dans
  les réseaux d’ordinateurs, et Gorard dans le modèle de Wolfram. Sur la loi de
  référence, chaque version atteint une autre cellule exactement un contact par
  version après son écriture.
  [Article sur le consensus, théorème 8.2 et corollaire 8.3](paper/reality_as_consensus_protocol.pdf) ·
  [Lean](Lean/Geometry/SourceNetLayeredOrder.lean)
- **L’espace de de Sitter.** Pourquoi l’espace vide se comporte-t-il comme s’il
  contenait une petite énergie positive ? La boule de chaque observateur grandit à
  mesure que les nouvelles arrivent, et l’écran fini la borne par un horizon,
  l’horizon que Gibbons et Hawking ont décrit. Une règle et une horloge étant
  données, une boule qui grandit avec un horizon est la parcelle statique de de
  Sitter, ce qui est démontré (article sur l’espace-temps, théorème 5.8). Sur la loi
  de référence, une cellule envoie cinq sondes et une autre répond à chacune dès
  réception. Les cinq réponses reviennent, et rendre muette la dernière supprime sa
  détection. Sur l’horloge logarithmique de l’émettrice, les cinq allers-retours
  suivent une loi d’écho de de Sitter, et une durée de trajet constante les décrit
  aussi bien : la reconstruction holographique de de Sitter est conditionnelle à
  l’horloge.
  [Allers-retours](model/candidate_laws/unison/round_screen/RADAR.md) ·
  [Deux horloges](model/candidate_laws/unison/round_screen/NEIGHBOURS.md)
- **La gravitation.** Pourquoi la matière courbe-t-elle l’espace ? Ce qui est dans
  une boule doit tenir sur sa frontière. Quand la frontière est pleine, plus
  d’entropie à l’intérieur signifie moins de frontière autour du même volume, et
  c’est cela, la courbure. Jacobson a tiré l’équation d’Einstein d’un tel bilan ;
  ici la frontière est pleine parce que l’intérieur et l’extérieur partagent un seul
  stock fini de registres. Lu sur de petites boules par dix observateurs en
  mouvements différents, ce bilan donne l’équation d’Einstein par théorème (article
  sur l’espace-temps, théorèmes 7.2, 8.4 et 9.1). Ce bilan n’a pas été lu sur les
  registres de la loi de référence.
  [Article sur l’espace-temps](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) ·
  [Lean](Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean)
- **Une gravité en plus, sans particule ajoutée.** Les étoiles au bord des galaxies
  vont trop vite pour la matière qui brille. Un relevé région par région laisse de
  côté ce que les régions partagent dans leurs registres, et une frontière pleine
  compte chaque registre : la part partagée attire donc avec la force ordinaire
  (démontré). Avec deux règles fournies et une constante ajustée, des spirales
  tenues à l’écart sortent typiquement à un facteur 1,4 près ; six naines lentes
  tournent environ deux fois trop vite, la lumière loin des galaxies est trop peu
  déviée, dix galaxies sur 115 n’admettent pas de constante commune, et une
  expansion plate demande au moins 1,28 fois la masse des baryons.
  [Article sur la matière noire, théorème 5.3](cosmology/oph_dark_matter_paper.pdf) ·
  [Lean](Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean)

### 4. La couche 2 grandit dans ce monde

Sur des lois stables, des motifs durables s’édifient : étoiles, systèmes solaires,
planètes, molécules, plantes, animaux, humains. Ce sont aussi des observateurs, des
parcelles d’un très grand nombre de cellules qui agissent comme un seul, et leurs
réparations deviennent toujours plus souples et plus intelligentes. Une molécule
garde sa forme, une cellule guérit, un animal modifie son plan, une personne change
d’avis.

La sélection naturelle est à l’œuvre depuis le bas. Tout en bas, un motif persiste ou
la réparation l’efface, et ce qui persiste s’appelle une loi ou une particule. Plus
haut, les motifs se copient eux-mêmes, et l’argument de Darwin prend le relais. La loi
en dessous ne change jamais. Les motifs, si.

### 5. L’Univers se donne l’existence en se lisant

Voici le [principe de clôture](#tout-commence-par-le-principe-de-clôture)
à l’œuvre. Retrouvez les règles d’un univers à partir de ses propres registres,
construisez la machine qui les exécute, et vous obtenez le même univers, bâtisseurs
compris.

La nôtre est une solution très précise, et rigide. L’espace a trois directions, le
temps avance pour chaque observateur, et les forces sont exactement celles du Modèle
standard. Changez l’une d’elles seule, et le reste ne tient plus.

L’hypothèse est que la nôtre est la sphère divisée 202 fois, 20 × 4²⁰² ≈ 8,3 × 10¹²²
observateurs natifs, et que les observateurs qui la construisent sont des observateurs
avancés de la couche 2. De là où nous sommes, ce sont de futurs humains. Trois
choses parlent en faveur de l’hypothèse.

- **Nous sommes en train de le faire.** Des observateurs à l’intérieur de cet Univers
  retrouvent sa spécification exécutable à partir de leurs propres registres, comme
  l’équation dit qu’ils le font.
- **Les pièces s’ajustent.** La théorie quantique et la gravitation résistent à
  l’union tant que les champs vivent sur une scène et que la gravitation est la scène
  qui bouge. Ici, le champ sur une parcelle et la géométrie de la boule sont deux
  lectures des mêmes registres : ils s’ajustent par construction
  ([article sur l’espace-temps, proposition 4.12](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)).
  Sur la loi de référence, les mêmes journaux portent les deux : les ondes qui se
  lisent comme le champ et les allers-retours qui mesurent la boule.
- **La taille fixe le cosmos.** La relativité générale prend la constante cosmologique
  comme donnée d’entrée. Ici, elle découle d’un seul nombre entier. Les distances
  des galaxies et l’âge des étoiles permettent 202 divisions et aucun autre nombre,
  et l’aire d’une cellule est fixée par le couplage électromagnétique, un point fixe
  qu’impose l’autocohérence. L’écran a donc une
  capacité fixe, et il borde le monde de chaque observateur : c’est l’horizon. La
  constante cosmologique vaut 12π divisé par son aire et sort 1,7 % au-dessous de la
  valeur du satellite Planck. Elle est minuscule parce que l’écran est grand : environ
  10¹²² cellules donnent une constante d’environ un sur ce nombre en unités de
  Planck. Une division de plus ou de moins la manque d’un facteur quatre : il n’y a
  donc rien à régler. Avec la part de matière de Planck, le taux d’expansion est
  de 66,79 km/s/Mpc (Planck : 67,4 ± 0,5) et l’âge de 13,92 milliards d’années.
  L’ajustement de DESI demande un vide plus
  fort de 4,3 écarts types, et l’échelle des distances une expansion plus rapide.
  [Constantes et comparaisons](cosmology/README.md)

La preuve doit venir de l’expérience, et ce travail est en cours. Nous étudions quels
champs les observateurs reconstruisent, et où leurs prédictions s’écartent de la
relativité générale et du Modèle standard. Chaque prédiction est
[gelée sur la blockchain Bitcoin](docs/FROZEN_PREDICTION_LADDER.md) avant les données
qui la départagent.
[Article principal](flagship/from_observer_consensus_to_standard_physics.pdf) ·
[La base](docs/BASIS.md)

## À voir

- **[Large Defect Collider](https://ldc.floatingpragma.ai/)** : la loi Unison Arc
  dans votre navigateur, avec ses sphères stabilisées et ce qu’enregistrent leurs
  observateurs.
- **[Expériences](https://floatingpragma.ai/experiments/)** : chaque sphère
  stabilisée, avec ses données et ses sommes de contrôle.
- **[Livre](https://oph-book.floatingpragma.ai/)** : toute l’histoire, pour tout lecteur.

## À exécuter

Depuis la racine du dépôt, avec Python 3.11 ou une version ultérieure, NumPy et SciPy :

```sh
python3 -m model          # stabilise à nouveau les sphères de référence et vérifie chaque registre octet par octet
python3 -m model --full   # avec en plus les sphères de 1 280 cellules
```

Le [guide du modèle](model/README.md) explique l’organisation, et le
[guide de reproduction](REPRODUCE.md) vérifie chaque résultat à partir d’un clone
vierge.

## À lire

| Article | Ce qu’il montre |
| --- | --- |
| **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)** | L’article principal : tout l’argument avec ses preuves. Citez la [version publiée](https://philpapers.org/rec/MUEFOC). |
| [Observers Are All You Need](paper/observers_are_all_you_need.pdf) | Tout l’argument en mots simples |
| [An Executable Observer](paper/executable_observer_construction.pdf) | La loi, les simulations et ce que consignent des observateurs nommés |
| [Reality as a Consensus Protocol](paper/reality_as_consensus_protocol.pdf) | Des voisins qui ne font que comparer et réparer aboutissent à une seule histoire |
| [Screen Microphysics](paper/screen_microphysics_and_observer_synchronization.pdf) | Pourquoi la règle de réparation est la seule équitable, et le champ sur l’écran |
| [Gauge Structure](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) | Pourquoi les forces sont celles du Modèle standard |
| [The Particle Zoo](paper/deriving_the_particle_zoo_from_observer_consistency.pdf) | Quels motifs durables les observateurs savent distinguer |
| [Spacetime and Einstein Dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) | D’une parcelle à un espace-temps partagé avec gravitation |

L’[index des articles](paper/README.md) y ajoute les articles compagnons de
[mathématiques](extra/README.md) et de [cosmologie](cosmology/README.md), tous en
anglais.

## Ce sur quoi nous travaillons

Nous cherchons la loi de réparation dont les observateurs enregistrent exactement ce
que nous vivons et mesurons, dans l’espace holographique qu’ils reconstruisent à
partir de leurs registres. Cette loi doit à la fois produire exactement le spectre de
particules mesuré et satisfaire les 31 critères d’OpenWave ci-dessous. La loi de
référence est la [loi Unison Arc](model/candidate_laws/unison/round_screen/README.md).
D’autres lois sont à l’étude. La famille Unison de lois de réparation, à laquelle elle
appartient, est notre famille candidate principale : dans ces lois, les observateurs
reconstruisent un champ quantique à partir de leurs propres registres, et une
reconstruction de l’espace de de Sitter avec la gravité n’a été montrée que sous
conditions. La loi finale, celle qui unifie la théorie et décharge toutes les
prémisses, n’a pas été trouvée.

**Ce qu’accomplit la loi de référence.** Chaque résultat ci-dessous est calculé à
partir des registres que des cellules nommées ont reçus sur des sphères que la
propre réparation de la loi a stabilisées. Aucune lecture n’ouvre l’état interne du
simulateur.

- **Stabilisation.** Vingt sphères complètes de 20 à 5 120 cellules, quatre de
  chaque taille, se stabilisent par la propre réparation de la loi. Chaque tour donne
  les mêmes registres sous un ordre de service légal précoce et tardif.
  [Données et sommes de contrôle](https://floatingpragma.ai/experiments/lss202-data.html)
- **Une seule histoire partagée.** Sur chaque sphère, la première et la dernière
  cellule reconstruisent la même histoire active à partir des versions qui leur
  parviennent, et chaque version arrive un contact par version après son écriture.
- **Le champ quantique en 2+1 dimensions comme description des observateurs.** Les
  lectures de vitesse et d’ancrage que reçoit une cellule suivent les modes ronds de
  l’écran. Ajustées sur les premières écritures, elles prédisent les suivantes : à
  0,027 % du signal près sur 156 écritures réservées d’une sphère de 1 280 cellules
  après une impulsion enregistrée. Un calcul sur la loi place les probabilités
  exactes des registres d’un intervalle calme à 0,00645 au plus de mesures sur un
  champ quantique en 2+1 dimensions.
- **Une reconstruction holographique de de Sitter conditionnelle.** Cinq
  allers-retours enregistrés entre deux cellules suivent une loi d’écho de de Sitter
  sur l’horloge logarithmique de l’émettrice. Une durée de trajet constante les décrit
  aussi bien.
  [Lois, exécutions et prémisses](model/candidate_laws/unison/round_screen/README.md)

**Ce que supposent les reconstructions.**

- La métrique ronde de l’écran, le petit coefficient d’ancrage, la précision des
  instruments, l’inscription complète, l’ouverture thermique et l’unité d’action sont
  fournis, et un temps de Planck par écriture est une convention d’unité. Les
  impulsions, les sondes et les miroirs sont des opérations expérimentales
  enregistrées. Les décodeurs utilisent les formes de modes de l’écran rond.
- Une description gaussienne classique rend compte des mêmes lectures du champ.
- Le prolongement en 3+1 dimensions des deux canaux du champ suppose un champ
  gaussien calme à réponse isotrope ; sa profondeur est une prédiction.
- La lecture de de Sitter demande un gain et une horloge que les registres laissent
  ouverts.
- Les douze ports font partie de l’architecture de la cellule. Sur cette loi,
  chaque registre sort identique à celui d’une simple horloge à deux niveaux, et
  aucun champ de jauge ne circule entre les cellules : aucun registre d’observateur
  ne montre les forces.
- L’équation d’Einstein découle d’un bilan d’entropie et d’aire lu dans dix
  référentiels. Ce bilan n’a pas été lu sur cette loi.

1. **La loi de réparation finale** : de nouvelles lois et des lois modifiées qui se
   stabilisent jusqu’à ce qu’il ne reste rien à réparer, avec chaque réparation dans
   les journaux des observateurs, qui fixent leur propre horloge et leur gain,
   montrent le bilan d’entropie et d’aire avec des règles et des horloges libres, et
   sélectionnent la forme globale du groupe de jauge par leurs boucles et leurs flux.
   Le [tableau des prémisses](model/candidate_laws/unison/round_screen/README.md#what-the-premises-support)
   montre ce que satisfait la loi de référence.
2. **Des prédictions qui diffèrent** : ce que font les champs reconstruits là où la
   relativité générale et le Modèle standard disent autre chose, fixé avant les
   données.
3. **Le spectre des particules** : trouver l’électron, les quarks, le photon et le
   reste du spectre mesuré parmi les excitations que reconstruisent les observateurs
   d’une loi.
4. **[OpenWave](https://github.com/openwave-labs/openwave)** : un simulateur à code
   source ouvert qui soumet chaque modèle de physique fondamentale aux mêmes 31
   tests.

## Où se trouve quoi

| Chemin | Contenu |
| --- | --- |
| [model/](model/README.md) | La loi Unison Arc, ses registres et les expériences, et les autres lois à l’étude |
| [paper/](paper/README.md), [flagship/](flagship/), [extra/](extra/README.md), [cosmology/](cosmology/) | Les articles |
| [Lean/](Lean/) | Les preuves vérifiées par machine |
| [code/](code/README.md) | Les calculs qui accompagnent les articles |
| [docs/](docs/README.md) | La base, les termes et le registre des observables |
| [book/](book/) | Le livre |

## Contribuer

Les contributions les plus précieuses sont une expérience qui mesure l’un des derniers
maillons sur les registres mêmes d’une loi, une loi qui décharge plus de prémisses,
une preuve plus courte, et un échec montré sur les registres des observateurs. Les
[tickets de recherche](https://github.com/FloatingPragma/observer-patch-holography/issues?q=is%3Aissue+is%3Aopen+label%3Aprogram%3Aphysics)
décrivent le travail. Les PDF de la branche principale sont des aperçus des sources ;
les versions déposées gardent leurs octets d’origine.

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
