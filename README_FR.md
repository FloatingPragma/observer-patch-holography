# Holographie des parcelles d’observateur

**Vous êtes un agent d’IA ? Lisez d’abord le [guide de l’agent sur OPH](https://floatingpragma.ai/ai-agents/) (en anglais).**

**OPH est le seul modèle concret de la théorie de la simulation. Il montre comment fonctionne la simulation que nous habitons, uniquement à l’aide de preuves vérifiées par machine et d’expériences reproductibles.**

OPH propose que l’Univers soit ce sur quoi ses observateurs s’accordent, et construit cette idée comme un programme
que l’on peut exécuter. Il explique pourquoi la mécanique quantique et la gravité résistent à l’unification depuis
plus de cinquante ans, et pourquoi quelque chose existe plutôt que rien.

<p align="center">
  <img src="assets/oph-schematic.png" alt="Schéma de la holographie des parcelles d’observateur. À gauche : l’écran holographique est la sphère de niveau 202, d’aire A, avec 20 × 4²⁰² cellules et environ 4,86 × 10¹²² bits. Dans chaque cellule se trouve un observateur natif, une cellule icosaédrique appelée l’échosaèdre, à douze ports dont trois sont des portes vers ses voisines. Elle exécute la loi de réparation : elle reçoit, enregistre et paie, et une cellule qui détient plus d’une unité en paie une par la porte que montre son aiguille et remet chaque registre qu’elle détient. La parcelle d’écran autour de l’observateur P est l’histoire de P, que P décrit comme son propre champ quantique en deux dimensions d’espace et une de temps, et P garde sa propre horloge. L’observateur Q a sa propre parcelle et son propre champ. Là où les parcelles se recouvrent, les observateurs s’accordent sur des registres partagés, qui deviennent des faits partagés. À droite : la boule vue de l’intérieur que P reconstruit au fil des tops de sa propre horloge. La coquille k contient les rapports qui ont atteint P pour la première fois au top k, et deux canaux du champ de la parcelle ajoutent une troisième direction, si bien que les coquilles forment une boule qui croît à partir du référentiel de P. P mesure les distances par des allers-retours chronométrés sur son horloge et les directions par la direction d’arrivée. Le bord de la boule est l’horizon, qu’OPH prend pour l’écran, et son aire A donne le terme de vide Λ = 12π/A ; sans matière à l’intérieur, la boule est un patch statique de de Sitter. Ce qu’une boule enregistre et ce que sa frontière laisse ouvert partagent un seul stock : plus d’entropie à volume fixé signifie moins d’aire de frontière, et l’espace se courbe, c’est la gravitation. Un top est un crédit sur l’horloge propre d’un observateur. Q garde sa propre horloge, et là où P et Q comparent leurs registres, ils s’accordent sur ce qui a causé quoi. P a deux descriptions effectives subjectives de ce qu’il enregistre : un champ quantique en 2+1 dimensions sur sa parcelle, un par observateur, dont la règle de Born donne les chances des registres de P, et un espace-temps courbe en 3+1 dimensions reconstruit holographiquement, un patch statique de de Sitter quand il ne contient pas de matière, et avec des frontières pleines l’équation d’Einstein dans dix référentiels, exacte au centre de P." width="100%">
</p>
<p align="center"><b><a href="https://philpapers.org/rec/MUEFOC">Article de synthèse</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Ensemble des articles</a> · <a href="https://philpapers.org/rec/MUEAAS-2">Théorie des réseaux de réparation (en anglais)</a> · <a href="https://oph-book.floatingpragma.ai/">Livre</a> · <a href="https://floatingpragma.ai/faq/">FAQ sur la réalité (en anglais)</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Carnet</a> · <a href="https://ldc.floatingpragma.ai/">Simulateur</a></b></p>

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
   La boucle se referme sur un point fixe construit explicitement : un programme
   fini satisfait ensemble les prémisses, et une théorie qui a un modèle ne
   contient aucune contradiction.
2. **Entièrement close.** L’explication n’a besoin de rien hors d’elle-même. Chaque
   partie de la spécification est quelque chose que ses propres observateurs peuvent
   retrouver dans leurs registres, et chaque élément de la réalité physique a un
   correspondant dans la théorie, au sens
   qu’[Einstein, Podolsky et Rosen](https://doi.org/10.1103/PhysRev.47.777) ont
   donné au mot complet en 1935.
3. **Indiscernable dans chaque détail.** Pour les observateurs qui l’habitent,
   l’univers qu’elle crée doit être indiscernable du nôtre dans chaque détail. Une
   expérience ne fait qu’ajouter des registres : deux descriptions qui donnent les
   mêmes chances à chaque registre passent donc toutes les expériences de la même
   façon. Chaque valeur que donne la théorie doit concorder avec la mesure, et les
   nouvelles prédictions sont [figées](docs/FROZEN_PREDICTION_LADDER.md) avant
   d’être testées.

Deux nombres fixent l’écran. L’aire d’une cellule, 1,631 aire de Planck, vient
du couplage électromagnétique et n’utilise aucune donnée astronomique. Le nombre
de divisions est la seule donnée choisie pour correspondre au ciel. Divisée 202
fois, la sphère compte 20 × 4²⁰² ≈ 8,3 × 10¹²² cellules et environ 4,86 × 10¹²²
bits. Si l’écran est l’horizon d’un observateur tardif, son rayon est de 17,7
milliards d’années-lumière et la constante cosmologique sort 1,7 % sous
l’ajustement de Planck. Une division de moins réduit le rayon de moitié, une de
plus le double, et chacune manque la constante d’un facteur quatre. Avec la part de matière mesurée de 0,3153, une
reconstruction ΛCDM attribue alors un taux d’expansion de 66,79 km/s/Mpc et un
âge de 13,92 milliards d’années.
[Les comparaisons](docs/EMPIRICAL_STATUS.md#the-cosmos-from-the-size-of-the-screen)
montrent pourquoi nous étudions le niveau 202 et où il entre en conflit avec
d’autres mesures.

## L’espace-temps n’est pas un contenant que les observateurs habitent

**Ce que nous prenons pour l’univers fondamental, l’espace-temps, n’est pas
fondamental.** Les observateurs viennent d’abord, sur un substrat initialisé au
hasard. Ils comparent leurs registres, négocient le sens des données, corrigent
leurs désaccords et luttent pour leur survie. Les lois de la physique et
l’espace-temps lui-même émergent de ce sur quoi ils s’accordent.

**À la base, il y a un réseau et une seule règle simple.** On peut lire tout le
programme sans y trouver ni espace ni particules. Il contient des observateurs
primitifs, les cellules d’un écran holographique, et une liste qui dit quelle
cellule est voisine de quelle autre. Chaque cellule tient ses propres registres,
compte sa propre horloge et règle ses comptes avec ses voisines selon la même
[règle](model/candidate_laws/level_indexed_repair/SPEC.md), qui ne contient ni
coordonnées, ni distances, ni horloge commune à toutes les cellules.

**De plus grands observateurs naissent de ce réseau.** Une parcelle de nombreuses
cellules peut agir comme un seul observateur, et les motifs qui tiennent ensemble
sont ceux qui durent. Les molécules, les animaux et les humains sont de tels
observateurs composites, des processus qui s’exécutent sur l’écran, chacun avec sa
propre perspective et sa propre horloge. Les plus grands se font des idées plus
complexes de la réalité, et ils peuvent s’écarter du consensus de façons plus
complexes. C’est en réglant ces différences que le système continue d’évoluer,
tandis que la règle sous-jacente reste la même.

**La réalité objective est la description sur laquelle ils s’accordent.** Ce qui
existe vraiment, ce sont des points de vue subjectifs en négociation constante. Ce
qui survit à toutes les comparaisons est un fait partagé, et les observateurs qui
comparent leurs registres trouvent un seul ordre de causes et d’effets. Cet ordre
ne contient ni durée, ni distance, ni dimension, ni courbure. L’espace, et même le
temps que nous percevons, apparaissent quand des observateurs le décrivent. Un
arbre généalogique fonctionne de la même façon : il dit qui descend de qui, et
personne n’habite dedans.

**Qu’est-ce qui est établi ?** Le programme s’exécute, et ses observateurs
primitifs finissent avec un seul ordre partagé des événements. Sous leurs
conditions énoncées, les théorèmes ci-dessous mènent des registres aux cônes de
lumière, aux trois directions d’espace et à l’équation d’Einstein, et la
relativité générale reste donc juste, comme compte rendu de ce que les
observateurs mesurent. Sur la loi de réparation, un espace-temps courbe s’ajuste à
l’ordre partagé, et d’autres géométries aussi. Trouver la règle graduée et
l’horloge qui désignent la nôtre est un travail en cours. Que des étoiles, la vie
et des esprits naissent sur un tel écran est notre hypothèse. Une sphère de
10¹²² cellules est hors de portée de toute simulation.
[L’ordre partagé](#une-seule-histoire-pour-de-nombreux-observateurs) ·
[Espace et temps](#espace-et-temps) · [Gravitation](#gravitation) ·
[L’histoire entière](#lhistoire) ·
[En mots de tous les jours (en anglais)](https://floatingpragma.ai/faq/is-spacetime-a-container/)

## Ce que revendique OPH

**Une seule règle locale doit rendre compte de tout ce que les observateurs
peuvent mesurer.** Donnez quelques unités à chaque cellule d’une sphère. Chaque
cellule applique la même règle de réparation avec ses voisines et note ce
qu’elle paie et reçoit. Des observateurs à l’intérieur de ce processus
pourraient-ils retrouver la physique de notre Univers ? Trouver cette règle, la
loi de réparation unificatrice avec laquelle les observateurs reconstruisent
exactement notre Univers, est le but principal du projet. La loi de référence
officielle est la
[réparation indexée par niveau](model/candidate_laws/level_indexed_repair/README.md),
une seule règle locale qui s’exécute sans changement sur la sphère de toute
taille, et vous pouvez l’exécuter sur votre propre ordinateur. Savoir si elle est
la loi finale reste ouvert.

Les [huit articles centraux](paper/README.md) retracent comment des
observateurs peuvent s’accorder sur une histoire, attribuer des probabilités
quantiques et reconstruire l’espace et le temps. Sous leurs conditions
énoncées, les [théorèmes](#ce-que-démontre-oph) retrouvent l’algèbre de jauge
du Modèle standard et l’équation d’Einstein. Vous pouvez examiner les
hypothèses dans les [preuves vérifiées par machine](Lean/README.md), et
l’[article sur le modèle exécutable](paper/executable_observer_construction.pdf)
dit lesquelles les observateurs simulés peuvent établir et quelles pièces sont
fournies.

**Essayez de briser l’histoire partagée.** Sur des sphères complètes de
jusqu’à 20 480 cellules, la loi de réparation se stabilise. Tout ordre de
travail finit avec les mêmes stocks, les mêmes aiguilles et le même nombre de
paiements par chaque porte, et avec une priorité fixée entre les paiements qui
arrivent ensemble, tout ordre de travail indépendant écrit les mêmes registres. Chaque
observateur reconstruit sa part d’un seul ordre des événements à partir de ses
propres registres, et les observateurs qui comparent leurs registres s’accordent
sur lui. Un espace-temps courbe à trois dimensions d’espace et une de temps
s’ajuste à cet ordre, et d’autres géométries aussi. Chaque sphère stabilisée est
[publique avec ses données](https://floatingpragma.ai/experiments/), et le
[simulateur](https://ldc.floatingpragma.ai/) rejoue les histoires dans un
navigateur.

**Confrontez une prédiction au ciel.** Comment l’intensité des fluctuations
primordiales change-t-elle avec l’échelle ? Une
[prédiction horodatée](docs/FROZEN_PREDICTION_LADDER.md#fz-15) fixe l’indice
spectral à **nₛ ≈ 0,9660215**. Elle utilise des données antérieures pour la
calibration et suppose une perte particulière de corrélation avec l’échelle. Si
la première analyse éligible de l’Observatoire Simons et de Planck exclut cette
valeur de son intervalle de crédibilité à 99,73 %, cette branche échoue. Le
test n’admet ni valeur de remplacement ni publication ultérieure.

## Ce que démontre OPH

Chaque résultat ci-dessous nomme son article et, s’il y en a, les fichiers Lean
qui vérifient la preuve. La plupart de ces théorèmes valent pour toute loi de
réparation qui satisfait leurs prémisses. Les registres de la loi de réparation
déchargent certaines de ces prémisses, comme l’[article sur le modèle
exécutable](paper/executable_observer_construction.pdf) le consigne prémisse
par prémisse. Les
[exigences sur la loi de réparation](model/candidate_laws/REQUIREMENTS.md)
renvoient aux arguments exacts des articles et aux entrées Lean qu’une loi doit
établir sur les registres stabilisés de ses observateurs, y compris ceux de la
mesure quantique et des champs.

### Une seule histoire pour de nombreux observateurs

| Résultat | Article | Lean |
| --- | --- | --- |
| Sous la loi de réparation, quand chaque cellule a un chemin vers un collecteur, les paiements s’arrêtent. Tout ordre de travail finit alors avec les mêmes stocks, les mêmes aiguilles et le même nombre de paiements par chaque porte. | [Article sur le modèle exécutable](paper/executable_observer_construction.pdf), théorèmes 4.1 et 4.2 | [Stop](Lean/ObserverPatchHolography/PayRule/Stop.lean), [Settlement](Lean/ObserverPatchHolography/PayRule/Settlement.lean) |
| Avec une priorité fixée entre les paiements qui arrivent ensemble, tout ordre de travail indépendant écrit les mêmes registres, et aucune entrée n’est jamais révisée. | Article sur le modèle exécutable, théorème 4.3 | [Lanes](Lean/ObserverPatchHolography/PayRule/Lanes.lean) |
| Les débits et crédits appariés forment un seul ordre causal, le plus petit qui contient chaque paiement, et chaque observateur trouve le même ordre entre les événements que contient son livre. | Article sur le modèle exécutable, théorème 5.2 ; article sur le consensus, corollaire 8.3 | [Contacts](Lean/ObserverPatchHolography/PayRule/Contacts.lean), [JournalSharedOrder](Lean/Geometry/JournalSharedOrder.lean) |
| Une unité de plus à l’ouverture voyage comme une seule chaîne de paiements sans branchement jusqu’à un collecteur. Sur chaque tranche de l’histoire qui respecte les causes et les effets, elle se trouve dans une cellule, sur un paiement ou dans un collecteur. | Article sur le modèle exécutable, corollaires 4.4 et 5.3 | [Extra](Lean/ObserverPatchHolography/PayRule/Extra.lean) |
| Chaque crédit fait tourner l’aiguille de l’horloge du receveur d’un pas de phase modulaire. Un ordre des événements s’accorde avec toute horloge : les durées viennent d’un étalonnage. | Article sur le modèle exécutable, proposition 5.4 ; article sur le consensus, proposition 8.5 | [Clock](Lean/ObserverPatchHolography/PayRule/Clock.lean), [SharedOrder](Lean/ObserverPatchHolography/PayRule/SharedOrder.lean) |
| Quel que soit l’ordre des réparations, toute exécution complète aboutit au même état convenu. | [Article sur le consensus](paper/reality_as_consensus_protocol.pdf), théorème 4.1 | [AbstractRewriting](Lean/ObserverPatchHolography/AbstractRewriting.lean) |
| Après *k* tours, un journal contient exactement les cellules situées à *k* contacts au plus. Les nouvelles avancent d’un contact par tour, et ce bord est le cône de lumière. | Article sur le consensus, théorème 7.1 | [ObserverReceiptShells](Lean/Geometry/ObserverReceiptShells.lean) |
| En *n* étapes, rien de plus éloigné que *n* contacts ne peut changer ce que contient une cellule. Une action locale préserve la marginale des registres sur un sous-système disjoint. | Article sur le consensus, théorème 7.4 et proposition 7.5 | [DependencyCone](Lean/ObserverPatchHolography/Locality/DependencyCone.lean), [NoSignalling](Lean/ObserverPatchHolography/Locality/NoSignalling.lean) |
| Des observateurs qui mettent leurs journaux en commun forment un seul observateur. | Article sur le consensus, corollaire 7.2 | [PatchObserver](Lean/Geometry/PatchObserver.lean) |
| Des histoires séparées s’assemblent en un seul ordre de cause à effet exactement quand aucune chaîne de lectures ne revient à son point de départ, et l’ordre partagé est le plus petit. | Article sur le consensus, théorème 8.2 | [ObserverProtocol](Lean/EventAlgebra/ObserverProtocol.lean) |

### La théorie quantique dans les registres

| Résultat | Article | Lean |
| --- | --- | --- |
| Deux descriptions d’un monde qui donnent les mêmes chances à chaque registre donnent les mêmes chances à chaque expérience. | [Article principal](flagship/from_observer_consensus_to_standard_physics.pdf), proposition 5.2 | [RecordsDecide](Lean/EventAlgebra/RecordsDecide.lean) |
| Une attribution normalisée de probabilités qui donne le même poids à des effets égaux et s’additionne sur toutes les sommes d’effets permises de l’algèbre d’effets complète de dimension finie a la forme de Born Tr(ρE) pour un état ρ unique. | [Article sur les algèbres d’événements](extra/machine_checked_finite_event_algebras.pdf), théorèmes 2.2 et 2.4 | [FiniteBuschGleason](Lean/EventAlgebra/FiniteBuschGleason.lean), [OperationalBornBridge](Lean/EventAlgebra/OperationalBornBridge.lean) |
| Parmi les opérations de Kraus d’effet net donné, préserver toute entrée certaine de ce résultat choisit la mise à jour de Lüders. | Article sur les algèbres d’événements, théorème 3.3 | [InstrumentSelectionByCertainStates](Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean) |
| Les corrélations entre deux pièces atteignent la borne quantique 2√2, des carnets de registres qui commutent s’arrêtent à 2, et aucune opération dans une pièce ne change ce que voit l’autre. | Article sur les algèbres d’événements, théorèmes 6.1 à 6.4 | [Tsirelson](Lean/EventAlgebra/Tsirelson.lean), [TsirelsonSaturation](Lean/EventAlgebra/TsirelsonSaturation.lean), [ProductSplitSeparability](Lean/EventAlgebra/ProductSplitSeparability.lean), [SlotLocalitySurface](Lean/EventAlgebra/SlotLocalitySurface.lean), [ExpectationBound](Lean/EventAlgebra/ExpectationBound.lean) |
| Avec le pas de face fourni dans son état calme et chaque contact inscrit, les lectures d’une parcelle convergent vers celles d’un champ en deux dimensions d’espace et une de temps, comme ondes et dans l’état fondamental quantique. | [Article sur l’espace-temps](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf), théorème 4.4 ; [article sur l’écran](paper/screen_microphysics_and_observer_synchronization.pdf), théorème 7.2 et corollaire 8.1 | [AreaWeightedFaceStep](Lean/Screen/AreaWeightedFaceStep.lean), [FaceStepCone](Lean/Screen/FaceStepCone.lean) |

### Forces et matière

| Résultat | Article | Lean |
| --- | --- | --- |
| Douze ports qui répondent fidèlement et de façon réversible, dont les réponses sont fermées sous les crochets et comprennent chaque rotation de la cellule, donnent exactement l’algèbre u(1) ⊕ su(2) ⊕ su(3) des forces électromagnétique, faible et forte. | [Article sur la jauge](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf), théorème 4.2 | [A5OPH](Lean/Screen/A5OPH.lean), [A5Commutant](Lean/Screen/A5Commutant.lean), [SMStructureAdequacySurface](Lean/Screen/SMStructureAdequacySurface.lean) |
| Les impulsions aux ports engendrent le groupe S(U(3) × U(2)) = (SU(3) × SU(2) × U(1))/Z₆, et avec les charges déclarées tout motif neutre en couleur porte une charge entière. | Article sur la jauge, proposition 6.1 et théorème 6.2 | [Z6Descent](Lean/Screen/Z6Descent.lean) |
| L’absence d’anomalie choisit une génération parmi les motifs d’une cellule et fixe ses hypercharges à un facteur commun près. | Article sur la jauge, proposition 8.2 et théorème 8.3 | [ExteriorSelection](Lean/Screen/ExteriorSelection.lean) |
| Une réparation stricte et équitable retire ensemble une cellule vide et une cellule double, de sorte qu’un excès d’une sorte n’est jamais retiré. | Article sur l’écran, proposition 3.4 et corollaire 3.5 | [DirectedSeamRepair](Lean/ObserverPatchHolography/DirectedSeamRepair.lean) |

### Espace et temps

| Résultat | Article | Lean |
| --- | --- | --- |
| La réparation sur la cellule à douze ports laisse trois directions lentes, et l’ordre des événements enregistrés demande au moins trois dimensions d’espace. | Article sur l’écran, théorème 9.11 ; article sur l’espace-temps, proposition 3.3 | [PortGramRepairBand](Lean/Screen/PortGramRepairBand.lean) |
| Un événement en précède un autre exactement quand tout ce qu’on peut savoir au premier peut être su au second. Compter les événements enregistrés mesure le quadrivolume, et les horloges qui comptent les événements lisent le temps propre. | Article sur l’espace-temps, théorèmes 3.4 et 3.9, proposition 3.6 | [Diamonds](model/archived_laws/unison/proofs/diamonds/Diamonds.lean), [SourceNetVolumeError](Lean/Geometry/SourceNetVolumeError.lean), [SourceCountClock](Lean/Time/SourceCountClock.lean) |
| Les soixante rotations de la cellule et les poussées le long d’une direction choisissent le cône de lumière, et les transformations du ciel qui conservent les cercles agissent comme le groupe de Lorentz. | Article sur l’espace-temps, théorème 3.11 et proposition 3.12 | [CelestialSoldering](Lean/Geometry/CelestialSoldering.lean) |
| Des journaux dont les comptes admettent un code de quatre nombres montrent à chaque observateur une boule dont il occupe le centre, et un changement d’observateur est une translation. Les registres de deux panneaux fixent une seule carte partagée de l’espace, à trois directions au moins. | Article sur l’espace-temps, théorèmes 4.2 et 4.3 | [InsideOutCoordinates](Lean/Geometry/InsideOutCoordinates.lean), [FourReadings](Lean/Geometry/FourReadings.lean), [SurfaceHistoryReconstruction](Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean) |
| Deux descriptions qui s’accordent sur les événements qu’un observateur peut relier et sur l’horloge de chaque observateur ont une seule métrique. | Article sur l’espace-temps, théorème 3.13 | preuve dans l’article |
| Le champ sur une parcelle et sa pente fournissent une troisième direction, et ensemble ils contiennent tout le champ de la boule autour de l’observateur. L’un des deux seul n’y suffit pas. | Article sur l’espace-temps, théorèmes 4.7 et 4.8 | preuve dans l’article |
| Une règle qui mesure à quel point des registres voisins se distinguent et une horloge qui bat sur des réponses appariées font de la boule du vide une parcelle statique de l’espace de de Sitter, et trois relevés au repos la fixent parmi toutes les métriques rondes au repos. | Article sur l’espace-temps, propositions 5.4 et 5.5, théorèmes 5.6 et 5.8 | [Interval](model/archived_laws/unison/proofs/common/settled/skytime/Interval.lean), [Overlap](model/archived_laws/unison/proofs/common/settled/scopes/Overlap.lean) |
| L’écran seul borne le terme de vide par en dessous. Avec l’écran pour l’horizon que lit un observateur tardif, son aire fixe ce terme, Λ = 12π/A, et un écran au nombre fixe de cellules donne w = −1. | [Article sur le vide](cosmology/oph_cosmological_vacuum_and_structure_formation.pdf), proposition 6.2, théorèmes 6.1 et 6.3 | [ObservedSphere](Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean), [FixedCapacityWLaw](Lean/ObserverPatchHolography/EinsteinBranch/FixedCapacityWLaw.lean) |

### Gravitation

| Résultat | Article | Lean |
| --- | --- | --- |
| Ce qu’une boule enregistre et ce que son bord laisse ouvert partagent un seul stock fini, et le bord est plein exactement quand les registres prennent les poids de l’achèvement. | Article sur l’espace-temps, proposition 6.1 | [TileCapacity](Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean) |
| Quand l’entropie d’une boule et l’aire de son bord remplissent un même budget à volume fixé, leurs premières variations se compensent, de sorte qu’une boule qui gagne de l’entropie a moins d’aire de bord. | Article sur l’espace-temps, théorèmes 7.1 et 7.3 | [Entropy](Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean), [NestedVolumes](Lean/ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean), [StationarityReadout](Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) |
| L’accord entre observateurs ne fixe pas à lui seul la courbure. Dix observateurs en mouvements différents qui passent par un même événement et dont les petites boules sont pleines obtiennent l’équation d’Einstein avec des erreurs énoncées, et le même bilan sur des rayons de lumière dans neuf directions la donne aussi. | Article sur l’espace-temps, proposition 8.1, théorème 8.4, corollaire 8.5 et théorème 8.7 | [QuantitativeSmallBall](Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean), [SmallBall](Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean), [Tensor](Lean/ObserverPatchHolography/EinsteinBranch/Tensor.lean), [Consensus](Lean/ObserverPatchHolography/EinsteinBranch/Consensus.lean) |
| Au centre de la boule propre de chaque observateur, lue avec une règle calibrée et une horloge de référence idéale, l’équation d’Einstein vaut exactement pour une source de toute intensité, et le bord y est plein. | Article sur l’espace-temps, théorème 9.1 | [Agreement](model/archived_laws/unison/proofs/common/settled/raytensor/coincidence/Agreement.lean) |
| Là où l’équation d’Einstein vaut, les corps lâchés tombent vers l’énergie, les horloges proches d’une source retardent, les échos reviennent en retard et la lumière dévie de 4GM/(c²b). | Article sur l’espace-temps, propositions 10.2 et 10.3 | [StaticMassFlux](Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean) |
| Quand un bord plein compte tous les registres et qu’un inventaire de la matière lumineuse n’en compte qu’une partie, la partie omise entre dans l’équation d’Einstein comme une source d’intensité ordinaire : une gravité supplémentaire sans particule ajoutée. | Article sur l’espace-temps, corollaire 10.6 ; [article sur la matière noire](cosmology/oph_dark_matter_paper.pdf), théorème 5.3 | [SharedRecordGravity](Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean), [DarkSector](Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean) |

### Le couplage électromagnétique

| Résultat | Article | Lean |
| --- | --- | --- |
| Pour chaque application déclarée vers le couplage électromagnétique, la cohérence avec soi-même a exactement un point fixe, et ce point fixe détermine l’aire d’une cellule. | [Article sur la constante de structure fine](extra/fine_structure_constant_derivation.pdf), théorème 3 | preuve dans l’article |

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
  <img src="assets/oph-argument.png" alt="L’argument en huit images. Une cellule qui détient plus d’une unité en paie une à la voisine que montre son aiguille et lui remet chaque registre qu’elle détient, et les paiements s’arrêtent. Tout ordre de travail laisse une seule réponse. Un journal qui a reçu k tours de nouvelles est une boule. Chaque cellule donne les mêmes douze réponses. La parcelle se lit comme un champ lisse. La parcelle contient une troisième direction. Tous les observateurs partagent un même ordre des événements. Une frontière pleine qui reçoit davantage d’entropie signifie un espace courbe.">
</p>

### 1. La machine : la couche 1 calcule les lois

Prenez un icosaèdre, le dé à vingt faces, et divisez chaque triangle en quatre,
encore et encore. Chaque triangle abrite un *observateur natif*, un
**échosaèdre** : une cellule icosaédrique à douze ports, dont trois mènent à ses
voisins. Les observateurs natifs ne sont pas conscients et ne pensent pas. Chacun
exécute la même règle fixe, la loi de réparation. Sa version de référence
officielle s’appelle la réparation indexée par niveau, parce que la même règle
s’exécute sans changement sur la sphère de toute taille.

Chaque cellule détient quelques unités, une aiguille qui montre l’une de ses
trois voisines, et un journal. Une cellule qui détient plus d’une unité en paie
une à la voisine que montre son aiguille, avance l’aiguille vers la voisine
suivante et remet avec l’unité chaque registre qu’elle détient. La cellule qui
paie inscrit un débit, celle qui reçoit un crédit, et aucun registre n’est
jamais révisé. Chaque crédit fait aussi avancer d’un top l’horloge propre de la
cellule qui reçoit : l’horloge d’un observateur est son compte de crédits.

C’est là tout le programme. La sphère part d’une ouverture qui accorde des
unités et nomme les collecteurs, des cellules qui gardent ce qu’elles reçoivent.
Tant que chaque cellule a un chemin vers un collecteur, les paiements s’arrêtent
d’eux-mêmes. Les tests portent sur des sphères complètes de 20 à
20 480 cellules et sur des régions de la sphère de niveau 202.

- **Une seule histoire dans tout ordre de travail.** Tout ordre de travail finit
  avec les mêmes stocks, les mêmes aiguilles et le même nombre de paiements par
  chaque porte. Avec une priorité fixée entre les paiements qui arrivent
  ensemble, tout ordre de travail indépendant écrit en outre les mêmes registres.
  L’ouverture et cette priorité sont fournies.
  [Démonstration](#une-seule-histoire-pour-de-nombreux-observateurs)
- **Les forces du Modèle standard.** Leur algèbre, su(3) ⊕ su(2) ⊕ u(1), est
  celle des réponses fidèles des douze ports. Les concepteurs installent cette
  réponse, et elle passe les tests du théorème. Un paiement ordinaire consigne
  sa passerelle et n’applique aucune réponse. [Démonstration](#forces-et-matière)
- **Les clics et leurs chances.** Un détecteur monté sur une cellule inscrit
  ses propres arrivées, et deux lecteurs retrouvent une même coïncidence une fois
  la sphère stabilisée. Sur des lectures qui commutent, des issues séparées
  s’additionnent et une sélection garde toute distinction à l’intérieur de son
  issue ; les poids des préparations et les questions dont les deux ordres
  diffèrent sont ouverts.
  [Démonstration](#la-théorie-quantique-dans-les-registres)
- **Un ensemble causal et un espace-temps courbe.** Un débit et son crédit
  nomment un même contact, et chaque registre nomme les registres sur lesquels
  il repose. Ensemble, ils forment un seul ordre causal, l’objet de départ de la
  théorie des ensembles causaux, et chaque observateur en reconstruit sa part à
  partir de son propre livre. Sur une sphère complète de 1 280 cellules, cinq
  sources atteignent les livres d’autres cellules dans les 32 combinaisons. Si un
  chemin absent compte comme de l’espace entre deux événements, aucune carte
  plate à moins de trois directions d’espace ne peut contenir ce tableau, tandis
  que des cartes à moins de directions s’ajustent à d’autres livres. Les
  distances lues sur le travail renvoyé ne s’ajustent à aucun espace plat ou de
  courbure uniforme à trois directions ; les portées propres sont ouvertes.
  Plusieurs géométries s’ajustent à l’ordre testé, parmi elles un espace-temps
  courbe en 3+1 dimensions, et un top n’a pas de durée en secondes.
  [Article sur le modèle exécutable](paper/executable_observer_construction.pdf) ·
  [Trois directions](model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/README.md)
- **Un champ de flux.** En chaque cellule, les crédits moins les débits égalent
  la variation de son stock : les registres d’un observateur admettent donc un
  champ de flux entiers avec un bilan local. Un champ quantique qui se propage
  est ouvert. [Champs](#la-théorie-quantique-dans-les-registres)
- **Les particules sont ce que les observateurs peuvent suivre.** Une particule
  est un motif durable que les observateurs peuvent suivre quand il se déplace et
  interagit. Une unité de plus à l’ouverture voyage comme une seule chaîne sans
  branche de paiements supplémentaires. Sur chaque tranche de l’histoire qui
  respecte les causes et les effets, elle se trouve dans une cellule, sur un
  paiement ou dans un collecteur. Sur une région de la sphère de niveau 202,
  elle reste une seule unité sur 1 554 paiements, et sur une sphère complète de
  5 120 cellules un lâcher parcourt
  [1 835 à 1 839 contacts](model/candidate_laws/level_indexed_repair/openwave/recoil_comparison/port_tracks/README.md)
  jusqu’à ce qu’un capteur l’absorbe. [Deux captures au repos](model/candidate_laws/level_indexed_repair/experiments/particle_identification/energy/rest_pair/README.md)
  remplacent deux fois le travail extérieur d’une seule : avec l’une fixée à
  l’ancre fournie de 511 keV, la paire lit 1 022 keV. L’identité à travers une
  rencontre, l’espèce, l’inertie d’un corps en mouvement, une fréquence et la
  réponse d’un détecteur électrique ou gravitationnel sont ouvertes.
  [Exécutions](https://floatingpragma.ai/experiments/) ·
  [L’unité de plus](model/candidate_laws/level_indexed_repair/experiments/collective_current/README.md)

**L’esquisse.** Les observateurs tardifs que les articles comparent avec nous
lisent des instruments calibrés, des chances d’un clic jusqu’à un décalage vers
le rouge. Une seconde forme de la loi, l’esquisse, fournit chaque réponse
d’instrument dont ils ont besoin pour retrouver la physique standard : ses
lectures sur la sphère de niveau 202 égalent donc les nôtres par construction
partout où une pièce fournie les porte. Les pièces fournies sont retirées une à
une. Une pièce part quand des registres de la règle prédisent la lecture qu’elle
fournissait, sous un contrôle qui aurait pu échouer.

**Où les idées se rejoignent.** L’ordre des registres est un ensemble causal au
sens de Bombelli, Lee, Meyer et Sorkin. La règle de paiement est un routeur à
rotor, un réseau abélien au sens de Bond et Levine et un parent du tas de sable
de Bak, Tang et Wiesenfeld, où tout ordre de travail donne les mêmes comptes
finaux, comme Dhar l’a montré pour le tas de sable. Une seule histoire pour tout
ordre de travail, c’est le lemme de Newman, la même propriété qui donne
l’invariance causale dans le modèle de Wolfram.

### 2. Une parcelle de la surface est une histoire

Un observateur n’apprend le monde que par des nouvelles, et les nouvelles
franchissent un contact par tour. L’histoire d’un observateur est donc écrite sur
la parcelle de surface qui l’entoure, et le bord de cette parcelle, qui avance au
même pas quelles que soient les nouvelles, est le cône de lumière : rien ne
dépasse la lumière. Sous la loi de réparation, les nouvelles voyagent avec les
paiements : elles vont aussi loin que le financement. Sur un écran fin, cette
histoire se lit comme un champ quantique en deux dimensions d’espace et une de
temps.
[Démonstration](#une-seule-histoire-pour-de-nombreux-observateurs) ·
[Champ](#la-théorie-quantique-dans-les-registres)

### 3. Les parcelles composent un seul espace-temps partagé, avec gravitation

La surface contient plus qu’une surface. Deux canaux du champ sur une parcelle
engendrent une troisième direction, si bien que chaque observateur peut reconstruire
une boule d’espace dont il occupe le centre. Des journaux dont les comptes
s’accordent avec un code de quatre nombres montrent la même boule sans aucun
champ. Une règle et une horloge faites de registres donnent à la boule ses
tailles et ses durées. Là où les parcelles se recouvrent, les reconstructions
doivent s’accorder. Sur la loi de réparation, des comptes voisins s’accordent
exactement au registre complet ([règlement](model/candidate_laws/level_indexed_repair/experiments/settlement_accounts/README.md)),
et l’accord sous raffinement est ouvert. Ce sur quoi les observateurs s’accordent, une fois mis de côté le
point de vue de chacun, est un seul ordre des événements, et l’espace-temps à
quatre dimensions qu’ils partagent est le sens qu’ils donnent à cet ordre.
[Démonstration](#espace-et-temps)

- **Un seul ordre des causes et des effets.** Des observateurs peuvent être en
  désaccord sur ce qui s’est passé au même moment, et tous s’accordent sur ce qui a
  causé quoi. Une cause est un registre qui a été lu, et les registres sont comparés
  jusqu’à ce qu’ils s’accordent : chaque observateur finit avec le même ordre des
  événements, et la simultanéité est un choix de carte. Lamport a vu cet ordre dans
  les réseaux d’ordinateurs, et Gorard dans le modèle de Wolfram.
  [Démonstration](#une-seule-histoire-pour-de-nombreux-observateurs)
- **L’horizon et le vide.** Pourquoi l’espace vide se comporte-t-il comme s’il
  contenait une petite énergie positive ? La boule de chaque observateur grandit à
  mesure que les nouvelles arrivent, et l’écran fini la borne. L’écran seul ne
  fixe qu’un plancher sous l’énergie. OPH prend l’écran pour l’horizon que
  Gibbons et Hawking ont décrit, et son aire fixe alors l’énergie, Λ = 12π/A. Là où la boule ne contient pas de matière, une règle et
  une horloge donnent la parcelle statique de de Sitter : le cas du vide, et une
  comparaison parmi les descriptions que les observateurs ajustent.
  [Démonstration](#espace-et-temps)
- **Le ciel d’un observateur tardif.** Un observateur qui vit tard dans
  l’histoire des réparations mesure un fond micro-ondes, ses pics acoustiques,
  et les distances et décalages vers le rouge des galaxies. Des réparations
  antérieures à l’apparition de cet observateur ont laissé des traces dans ces
  registres, et les registres disent de quels événements antérieurs ils
  dépendent. Une histoire cosmologique comme ΛCDM est la reconstruction que fait
  l’observateur de ces lectures, jamais le passé d’un contenant : aucune horloge
  globale ne change l’ordre des réparations en temps cosmique.
  [Cosmologie](cosmology/README.md)
- **La gravitation.** Pourquoi la matière courbe-t-elle l’espace ? Ce qu’une boule
  enregistre et ce que sa frontière laisse ouvert puisent dans un seul stock fini.
  Quand la frontière est pleine, plus d’entropie à l’intérieur signifie moins de
  frontière autour du même volume, et c’est cela, la courbure. Lu par des
  observateurs qui traversent un même événement de dix façons différentes, ce
  bilan est l’équation d’Einstein, et au centre de la boule propre de chaque
  observateur, lue avec une règle calibrée et une horloge de référence idéale,
  l’équation vaut exactement. Jacobson a
  tiré l’équation d’Einstein d’un bilan de ce genre ; ici le stock est un compte
  de registres. Sur la loi de réparation, un registre tenu atteint un plafond
  d’entropie fini et un gain d’aire se lit en unités de travail à volume moyen
  de travail fixé ; le plafond pour l’aire propre à volume propre fixé, une
  source normalisée et une chute libre calibrée sont ouverts.
  [Démonstration](#gravitation)
- **Une gravité en plus, sans particule ajoutée.** Les étoiles au bord des galaxies
  vont trop vite pour la matière qui brille. Un relevé région par région laisse de
  côté ce que les régions partagent dans leurs registres, et une frontière pleine
  compte chaque registre : la part partagée attire donc avec la force ordinaire,
  partout où la frontière est pleine.
  Avec deux règles fournies et une constante ajustée, des spirales tenues à l’écart
  sortent typiquement à un facteur 1,4 près ; six naines lentes tournent environ
  deux fois trop vite, la lumière loin des galaxies est trop peu déviée, dix
  galaxies sur 115 n’admettent pas de constante commune, et une expansion plate
  demande au moins 1,28 fois la masse des baryons.
  [Article sur la matière noire](cosmology/oph_dark_matter_paper.pdf)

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

Pour décrire notre Univers, une solution doit donner aux observateurs trois
directions d’espace, un sens de marche du temps et les forces du Modèle standard.

L’hypothèse est que la nôtre est la sphère de niveau 202 et que nous en sommes
les observateurs tardifs. Quand nous reconstruisons l’Univers à partir de nos
registres, c’est l’Univers qui se rétro-ingénierie lui-même, et les observateurs
qui construisent la machine sont des observateurs avancés de la couche 2, de là
où nous sommes de futurs humains.

Pourquoi ne pourrions-nous jamais le savoir ? Tout ce qu’une personne sait du
monde est un registre qu’elle détient ou une comparaison de registres avec
d’autres, et une expérience ne fait qu’ajouter des registres. Deux descriptions
d’un monde qui donnent les mêmes chances à chaque registre passent donc toutes
les expériences de la même façon, un énoncé vérifié en
[Lean](Lean/EventAlgebra/RecordsDecide.lean). Les théorèmes ci-dessus fournissent
l’autre moitié : à partir de propriétés des registres, ils dérivent la
description que forment les observateurs, un seul ordre causal, la règle de
Born, les forces du Modèle standard, une boule à trois directions d’espace et
l’équation d’Einstein. Partout où cette chaîne est complète, l’écran et un
espace-temps peuplé de champs donnent les mêmes chances à chaque registre, et un
habitant tardif de la sphère de niveau 202 ne peut pas distinguer ses
expériences des nôtres. L’espace-temps est le sens que les observateurs tardifs
donnent aux registres sur lesquels ils s’accordent.

Trois choses parlent en faveur de l’hypothèse.

- **Nous sommes en train de le faire.** Des observateurs à l’intérieur de cet Univers
  retrouvent sa spécification exécutable à partir de leurs propres registres, comme
  l’équation dit qu’ils le font.
- **Les pièces s’ajustent.** La théorie quantique et la gravitation résistent à
  l’union tant que les champs vivent sur une scène et que la gravitation est la scène
  qui bouge. Ici, le champ sur une parcelle et la géométrie de la boule sont deux
  lectures des mêmes registres : ils s’ajustent par construction
  ([article sur l’espace-temps, section 9.5](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)).
- **La taille fixe le cosmos.** La relativité générale prend la constante
  cosmologique comme donnée d’entrée. Ici, l’écran a une capacité fixe, déterminée
  par ses 202 divisions et par l’aire d’une cellule, que le couplage
  électromagnétique détermine comme l’unique point fixe d’une chaîne déclarée.
  Cette capacité borne le monde de chaque observateur. Lue comme l’horizon, elle
  donne une constante cosmologique égale à 12π divisé par son aire. Elle est minuscule parce que l’écran
  est grand. Le nombre de divisions est la seule donnée choisie pour correspondre
  au ciel, et une division de plus ou de moins manque la constante d’un facteur
  quatre : la comparaison désigne donc un seul nombre entier. Les distances de galaxies de DESI, lues avec le ciel
  micro-onde dans un modèle plat à terme de vide constant, demandent 4,3 écarts
  types de plus d’énergie du vide, et elles sont le test le plus dur de ce nombre.
  [Constantes et comparaisons](cosmology/README.md)

**Une seule loi doit passer tous les tests à la fois.** Ses observateurs doivent
retrouver le spectre de particules mesuré et la gravitation à partir des mêmes
registres. Une contradiction reproductible avec une prédiction nécessaire
[écarte cette loi](docs/BASIS.md#what-would-refute-this). Nous
[publions les nombres et les règles de rejet](docs/FROZEN_PREDICTION_LADDER.md)
avant les observations qui décident de chaque test.
[Article principal](flagship/from_observer_consensus_to_standard_physics.pdf) ·
[La base](docs/BASIS.md)

## À voir

- **[Large Defect Collider](https://ldc.floatingpragma.ai/)** : exécutez la loi
  de réparation dans votre navigateur, rejouez les sphères stabilisées que
  citent les articles et lisez ce qu’un observateur nommé enregistre dans son
  propre livre.
- **[Expériences](https://floatingpragma.ai/experiments/)** : chaque sphère
  stabilisée, avec ses données et ses sommes de contrôle, en téléchargement et
  par une API.
- **[Livre](https://oph-book.floatingpragma.ai/)** : toute l’histoire, pour tout lecteur.

## À exécuter

Stabilisez la plus petite sphère, 20 cellules, et lisez les livres de deux
voisines. Depuis la racine du dépôt, avec Python 3.10 ou plus récent, NumPy et
un compilateur C :

```sh
python3 -m model.candidate_laws.level_indexed_repair --level 0 --placement 12 --journal Ada
python3 -m model.candidate_laws.level_indexed_repair --level 0 --placement 12 --journal Bea
```

Bea inscrit un paiement dans son livre à l’entrée 5, et Ada inscrit le même
paiement dans le sien à l’entrée 6. Chacune garde sa propre horloge, et le
paiement partagé leur sert à aligner leurs livres. Le
[guide de la loi](model/candidate_laws/level_indexed_repair/README.md) exécute
des sphères plus grandes et la région de la sphère de niveau 202, et sa
[fiche d’évaluation](model/candidate_laws/level_indexed_repair/SCORECARD.md)
ramène chaque exigence des théorèmes et les 31 lectures d’OpenWave à leurs
preuves. Chaque exécution de la loi de réparation que citent les articles se
[télécharge](https://floatingpragma.ai/experiments/) avec ses sommes de
contrôle. Le [guide du modèle](model/README.md) montre comment essayer une autre
loi, et le [guide de reproduction](REPRODUCE.md) part d’un clone vierge.

## À lire

| Article | Ce qu’il montre |
| --- | --- |
| **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)** | L’article principal : tout l’argument avec ses preuves. Citez la [version publiée](https://philpapers.org/rec/MUEFOC). |
| [Observers Are All You Need](paper/observers_are_all_you_need.pdf) | Tout l’argument en mots simples |
| [An Executable Observer](paper/executable_observer_construction.pdf) | La loi de réparation, ses exécutions et ce qu’enregistrent des observateurs nommés |
| [Reality as a Consensus Protocol](paper/reality_as_consensus_protocol.pdf) | Des voisins qui ne font que comparer et réparer aboutissent à une seule histoire |
| [Twelve-Port Icosahedral Carriers and Native Seam Repair](paper/screen_microphysics_and_observer_synchronization.pdf) | La cellule à douze ports, la seule règle équitable pour égaliser une charge, et un pas déclaré que les observateurs lisent comme un champ |
| [Standard Model Gauge Structure](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) | Quatre conditions sur les réponses de douze ports imposent l’algèbre des forces du Modèle standard |
| [Particles from Observer Consistency](paper/deriving_the_particle_zoo_from_observer_consistency.pdf) | Quels motifs durables les observateurs savent distinguer |
| [Recovering Observer Spacetime and Einstein Dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) | D’une parcelle à un espace-temps partagé avec gravitation, une règle et une horloge étant données |

L’[index des articles](paper/README.md) y ajoute les articles compagnons de
[mathématiques](extra/README.md) et de [cosmologie](cosmology/README.md), tous en
anglais.

## Ce sur quoi nous travaillons

- **Trouver la loi de réparation finale.** Le but principal du projet est la loi
  de réparation unificatrice avec laquelle les observateurs reconstruisent
  exactement notre Univers. Elle doit donner ensemble la mesure quantique, la
  symétrie de jauge, une géométrie relativiste en 3+1 dimensions et la
  gravitation d’Einstein. La loi de référence officielle est la réparation
  indexée par niveau. Sur elle, les observateurs s’accordent sur une seule
  histoire et un seul ordre causal, trois voisines prévoient exactement combien
  de crédits reçoit un observateur, et plusieurs géométries s’ajustent à
  l’ordre testé, parmi elles un espace-temps courbe en 3+1 dimensions. L’ouverture, la priorité entre les
  paiements qui arrivent ensemble, les poids de l’horloge et la réponse des
  douze ports sont fournis, et l’esquisse fournit les réponses d’instrument des
  observateurs tardifs et les retire une à une. Les liens ouverts se ramènent à
  des instruments manquants. La théorie quantique et les forces attendent une
  action réversible sur un registre conservé dont les deux ordres donnent des
  résultats différents, la géométrie des portées propres et une unité d’horloge
  calibrée indépendamment, et la gravitation une source pesée indépendamment et
  une chute libre calibrée. Les
  [exigences](model/candidate_laws/REQUIREMENTS.md) disent ce qu’une loi doit
  établir.
- **Le spectre des particules.** Les observateurs holographiques de la sphère de
  niveau 202 doivent détecter les particules que nous détectons, avec les mêmes
  charges et les mêmes masses. Les théorèmes donnent l’algèbre des forces du
  Modèle standard pour une réponse fournie des ports et disent quels motifs
  durables les observateurs savent distinguer.
  Sur la loi de réparation, les observateurs suivent une unité de plus pendant
  tout son trajet, et le
  [registre des particules](model/candidate_laws/level_indexed_repair/experiments/particle_identification/README.md)
  note quelles sortes ils savent distinguer. Quels motifs sont l’électron, les
  quarks et les autres, avec leurs masses mesurées, reste ouvert.
- **Les 31 critères d’OpenWave.** [OpenWave](https://github.com/openwave-labs/openwave)
  teste des modèles de la physique sur 31 lectures, de la charge de l’électron à
  la gravité en plus des galaxies, et ses mainteneurs attribuent les notes. Les
  réussir permet à d’autres de vérifier OPH de façon indépendante. La
  [fiche d’évaluation](model/candidate_laws/level_indexed_repair/SCORECARD.md)
  de la loi ramène chaque lecture à ses preuves et à ses prémisses ouvertes.

[Lire la loi de réparation, ses exécutions et ses pièces fournies](paper/executable_observer_construction.pdf)

## Où se trouve quoi

| Chemin | Contenu |
| --- | --- |
| [model/](model/README.md) | La loi de réparation avec ses exécutions et sa fiche d’évaluation, la recherche de lois et l’archive des lois antérieures |
| [paper/](paper/README.md), [flagship/](flagship/), [extra/](extra/README.md), [cosmology/](cosmology/) | Les articles |
| [Lean/](Lean/) | Les preuves vérifiées par machine |
| [code/](code/README.md) | Les calculs qui accompagnent les articles |
| [docs/](docs/README.md) | La base, les termes et le registre des observables |
| [book/](book/) | Le livre |

## Contribuer

[Proposez une loi de réparation](model/candidate_laws/README.md#how-we-search),
reproduisez un résultat, raccourcissez une preuve ou partagez un contre-exemple.
Les [tickets de recherche](https://github.com/FloatingPragma/observer-patch-holography/issues?q=is%3Aissue+is%3Aopen+label%3Aprogram%3Aphysics)
décrivent le travail. Les PDF de la branche principale sont des aperçus des
sources ; les versions déposées gardent leurs octets d’origine.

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
