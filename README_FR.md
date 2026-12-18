# Holographie des parcelles d’observateur

**OPH propose que l’Univers soit ce sur quoi ses observateurs s’accordent, et construit cette idée comme un programme que l’on peut exécuter.**

<p align="center">
  <img src="assets/oph-schematic.png" alt="Schéma de la holographie des parcelles d’observateur. À gauche : l’écran holographique est la sphère de niveau 202, d’aire A et d’une capacité d’environ 4,86 × 10¹²² bits, avec un observateur natif dans chaque cellule icosaédrique, l’échosaèdre, qui lit, enregistre et agit. La parcelle d’écran autour de l’observateur P est l’histoire de P, que P décrit comme son propre champ quantique en deux dimensions d’espace et une de temps, et l’observateur Q a sa propre parcelle et son propre champ. Là où les parcelles se recouvrent, les observateurs s’accordent sur des registres partagés, qui deviennent des faits partagés. À droite : la boule vue de l’intérieur que P reconstruit au fil des tops de sa propre horloge. La coquille k contient les rapports qui ont atteint P pour la première fois au top k, et deux canaux du champ de la parcelle ajoutent une troisième direction, si bien que les coquilles forment une boule qui croît à partir du référentiel de P. P mesure les distances par des allers-retours chronométrés sur son horloge et les directions par la direction d’arrivée. Le bord de la boule est l’horizon, qui est l’écran : la parcelle statique de de Sitter, avec Λ = 12π/A. Tout ce que contient la boule doit tenir sur l’aire de son horizon : là où de l’entropie entre à volume fixé, le bord paie en aire et les coquilles autour d’une source se contractent, et c’est la gravitation. L’observateur Q garde sa propre horloge, et P et Q s’accordent là où ils peuvent comparer leurs registres. P a deux descriptions effectives subjectives de ce qu’il enregistre : un champ quantique en 2+1 dimensions sur sa parcelle, un par observateur, dont la règle de Born donne les chances des registres de P, et un espace-temps de de Sitter à quatre dimensions reconstruit holographiquement, démontré pour une règle et une horloge données, avec la gravitation issue de la limite de surface et l’équation d’Einstein, démontrée dans dix référentiels." width="100%">
</p>
<p align="center"><b><a href="https://philpapers.org/rec/MUEFOC">Article de synthèse</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Ensemble des articles</a> · <a href="https://oph-book.floatingpragma.ai/">Livre</a> · <a href="https://floatingpragma.ai/faq/">FAQ sur la réalité (en anglais)</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Carnet</a> · <a href="https://floatingpragma.ai/oph/simulation">Simulation</a></b></p>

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
computationnelle : une sphère de cellules qui part d’un état uniformément aléatoire,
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
  gravitation, est un théorème dont les prémisses sont énoncées. [Les articles](paper/README.md)
- **Théorèmes vérifiés par machine.** Lean vérifie les preuves à chaque modification,
  sans admission et sans axiome de notre cru. [Bibliothèque Lean](Lean/README.md)
- **Preuve par simulation.** Une seule loi locale fixe s’exécute, et les registres de
  ses observateurs déchargent les prémisses dont les théorèmes ont besoin. Chacun peut
  les relancer. [À exécuter](#à-exécuter) · [Expériences](https://floatingpragma.ai/experiments/reciprocal-seam.html)
- **Complétude.** Une seule loi porte la chaîne qui va d’un écran holographique
  initialisé au hasard aux registres quantiques, aux forces du Modèle standard, aux
  excitations durables, à l’espace-temps partagé avec gravitation et à la constante
  cosmologique.

Là où le dossier est plus faible, nous le disons.

- **Écarts avec les ajustements ΛCDM.** La constante cosmologique sort 1,7 % sous la
  valeur du satellite Planck. L’ajustement de DESI veut un vide plus fort de 4,3 écarts
  types, et l’échelle des distances une expansion plus rapide que nos 66,79 km/s/Mpc.
- **Preuves conditionnelles.** L’espace de de Sitter est démontré pour une règle et
  une horloge données ; que les instruments des observateurs eux-mêmes soient cette
  règle et cette horloge attend une preuve formelle. L’équation d’Einstein découle par
  théorème de l’équilibre entre entropie et aire sur de petites boules vues dans dix
  référentiels ; le modèle montre cet équilibre au centre d’une boule avec un lecteur
  étalonné, et la lecture avec des règles et des horloges libres, dans dix
  référentiels, est en cours.
- **Le spectre des particules.** Parmi les excitations qu’enregistrent les
  observateurs de la loi de référence, nous ne détectons pas le spectre de particules
  mesuré. Quelles excitations seraient l’électron, les quarks et le photon, et quelles
  boucles et quels flux sélectionnent la forme globale du groupe de jauge, reste
  ouvert. Le [tableau de bord](model/candidate_laws/reciprocal_seam_v5/SCORECARD.md)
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
exécute une seule règle de réparation, toujours la même. La règle de référence
actuelle est la
**[loi de la couture réciproque](model/candidate_laws/reciprocal_seam_v5/README.md)**.

Chaque cellule contient zéro, une ou deux unités. Quand une cellule pleine
rencontre une voisine vide, elles finissent avec une unité chacune. Quand deux
voisines diffèrent d’une unité, une pièce équitable gardée dans la couture qui les
sépare décide laquelle garde l’unité en trop. La couture enregistre la charge
électrique qui l’a traversée. Chaque observateur tient un journal, y ajoute ce que
ses voisins savaient un tour plus tôt et le ferme quand un tour n’apporte plus de
nouvelles.

C’est là tout le programme. La sphère part d’un état uniformément aléatoire,
c’est-à-dire de rien, et les cellules réparent jusqu’à ce qu’il ne reste plus rien à
réparer. Ce que leurs réparations laissent debout, ce sont les lois de la physique.

- **Une seule histoire, et aucun véritable état de repos.** Quel que soit l’ordre
  dans lequel les voisins comparent leurs notes, il en sort la même histoire
  partagée, vérifié en Lean pour tout réseau fini. Aucun registre ne porte donc
  d’horaire maître, et avec le seul cône de lumière rond que laissent les rotations
  d’une cellule, rien ne marque qui est vraiment au repos.
  [Article sur le consensus, théorèmes 4.1 et 7.3](paper/reality_as_consensus_protocol.pdf) ·
  [Article sur l’espace-temps, théorème 3.11](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)
- **Les forces du Modèle standard.** Douze ports qui répondent fidèlement et
  tournent avec la cellule laissent exactement une algèbre de forces,
  su(3) ⊕ su(2) ⊕ u(1) : forte, faible et électromagnétique. Dans les registres de
  la sphère de niveau 202, les douze réponses sont indépendantes, la plus faible à
  14,58 erreurs types.
  [Article sur la jauge](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf)
- **Un seul résultat, et rien ne s’effondre.** Une mesure a un seul résultat parce
  qu’elle écrit un registre. Avant cela, un observateur tient des attentes, et des
  chances qui s’additionnent sur des registres séparés suivent la règle de Born,
  changent selon la règle de Lüders quand un registre est appris et ne portent aucun
  signal vers des observateurs éloignés, comme l’ont trouvé Gleason, Busch et
  Lüders. L’état quantique est la comptabilité d’un lecteur, et rien de physique ne
  saute.
  [Article sur les algèbres d’événements, théorèmes 2.4, 3.2 et 6.4](extra/machine_checked_finite_event_algebras.pdf) ·
  [Lean](Lean/EventAlgebra/OperationalBornBridge.lean)
- **Les particules sont ce que la réparation ne peut pas effacer.** Prenez
  n’importe laquelle des 352 paires complètes de charges différentes trouvées dans
  les registres et laissez-la évoluer. Aussi tard qu’un observateur de la paire
  regarde, ses propres lectures de charge montrent les deux partenaires qui
  échangent leurs places comme le fait une onde.
  [Article sur les particules](paper/deriving_the_particle_zoo_from_observer_consistency.pdf) ·
  [Excitations dans le Collider](https://ldc.floatingpragma.ai/v5/catalogue.html)

### 2. Une parcelle de la surface est une histoire

Les nouvelles avancent d’un contact par tour. Après *k* tours, un journal contient
exactement les cellules situées à *k* contacts au plus : une parcelle de la sphère
stabilisée. Son bord avance d’un contact par tour, quelles que soient les nouvelles,
et ce bord est le cône de lumière : voilà pourquoi rien ne dépasse la lumière
([article sur le consensus, théorème 7.1](paper/reality_as_consensus_protocol.pdf),
[Lean](Lean/Geometry/PatchObserver.lean)). L’histoire d’un observateur est donc écrite sur la parcelle de surface qui
l’entoure, et sur un écran fin cette histoire se lit comme un champ quantique en
deux dimensions d’espace et une de temps.

- Sept observateurs de la sphère de niveau 202 retrouvent leurs sept journaux en
  entier, soit 1 594 628 602 entrées, à partir des seules comparaisons faites sur
  la surface.
  [Article sur le modèle exécutable](paper/executable_observer_construction.pdf)

### 3. Les parcelles composent un seul espace-temps partagé, avec gravitation

La surface contient plus qu’une surface. Deux canaux du champ sur une parcelle
engendrent une troisième direction, si bien que chaque observateur reconstruit une
boule d’espace autour de lui. Là où les parcelles se recouvrent, les
reconstructions s’accordent, et les observateurs partagent un même ordre des
événements : un seul espace-temps à quatre dimensions, qu’ils vivent ensemble.

- **Trois dimensions à partir de deux.** Chaque observateur garde un compte qui lui
  est propre et trois coordonnées. Un changement exact d’observateur restitue les
  1 069 414 080 comptes, et les positions à chaque compte forment des boules
  emboîtées. Quand on retient ses réponses directes, l’ordre de 86 527 événements
  revient en entier, et dans la famille de cartes testée il faut trois dimensions
  d’espace pour le contenir.
  [Reconstruction holographique](model/candidate_laws/reciprocal_seam_v5/research/holography/README.md) ·
  [Monde holographique](https://ldc.floatingpragma.ai/v5/?mode=world)
- **Un seul ordre des causes et des effets.** Des observateurs peuvent être en
  désaccord sur ce qui s’est passé au même moment, et tous s’accordent sur ce qui a
  causé quoi. Une cause est un registre qui a été lu, et les registres sont comparés
  jusqu’à ce qu’ils s’accordent : chaque observateur finit avec le même ordre des
  événements, et la simultanéité est un choix de carte. Lamport a vu cet ordre dans
  les réseaux d’ordinateurs, et Gorard dans le modèle de Wolfram.
  [Article sur le consensus, théorème 8.2 et corollaire 8.3](paper/reality_as_consensus_protocol.pdf) ·
  [Lean](Lean/Geometry/SourceNetLayeredOrder.lean)
- **L’espace de de Sitter.** Pourquoi l’espace vide se comporte-t-il comme s’il
  contenait une petite énergie positive ? La boule de chaque observateur grandit à
  mesure que les nouvelles arrivent, et l’écran fini la borne par un horizon,
  l’horizon que Gibbons et Hawking ont décrit. Une règle et une horloge étant
  données, une boule qui grandit avec un horizon est la parcelle statique de de
  Sitter, ce qui est démontré (article sur l’espace-temps, théorème 5.8) ; la preuve
  que ce sont la règle et l’horloge d’instruments indépendants reste à faire.
- **La gravitation.** Pourquoi la matière courbe-t-elle l’espace ? Ce qui est dans
  une boule doit tenir sur sa frontière. Quand la frontière est pleine, plus
  d’entropie à l’intérieur signifie moins de frontière autour du même volume, et
  c’est cela, la courbure. Jacobson a tiré l’équation d’Einstein d’un tel bilan ;
  ici la frontière est pleine parce que l’intérieur et l’extérieur partagent un seul
  stock fini de registres. Lu sur de petites boules par dix observateurs en
  mouvements différents, ce bilan donne l’équation d’Einstein par théorème (article
  sur l’espace-temps, théorèmes 7.2, 8.4 et 9.1), et le modèle exécutable montre le bilan : sur les registres de niveau 202,
  un lecteur étalonné trouve l’entropie et l’aire exactement équilibrées, et à volume
  fixe l’aire se contracte comme prévu, −0,0975 contre −0,0968. La même lecture avec
  des règles et des horloges libres, dans dix référentiels, est en cours.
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
- **Les pièces s’ajustent.** Une seule règle locale porte, dans le même processus, les
  forces du Modèle standard, des registres quantiques et la géométrie derrière la
  gravitation. La théorie quantique et la gravitation résistent à l’union tant que
  les champs vivent sur une scène et que la gravitation est la scène qui bouge. Ici,
  le champ sur une parcelle et la géométrie de la boule sont deux lectures des mêmes
  registres : ils s’ajustent par construction
  ([article sur l’espace-temps, proposition 4.12](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)).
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

- **[Large Defect Collider](https://ldc.floatingpragma.ai/v5/?mode=world)** : survolez le
  monde holographique des observateurs de niveau 202, rejouez leurs registres et
  parcourez le [tableau du Modèle standard](https://ldc.floatingpragma.ai/v5/standard-model.html).
- **[Expériences](https://floatingpragma.ai/experiments/reciprocal-seam.html)** : chaque
  simulation avec ses données, ses sommes de contrôle et son résultat.
- **[Livre](https://oph-book.floatingpragma.ai/)** : toute l’histoire, pour tout lecteur.

## À exécuter

Depuis la racine du dépôt, avec Python 3.11 ou une version ultérieure :

```sh
python3 -m model                          # la loi de la couture réciproque face à ses lectures enregistrées
python3 -m model --full                   # avec en plus les quatre petites sphères complètes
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
partir de leurs registres. Cette loi doit à la fois produire exactement le spectre
de particules mesuré et satisfaire aux 31 critères d’OpenWave ci-dessous. La loi de
référence est la version 5 de la [loi de la couture
réciproque](model/candidate_laws/reciprocal_seam_v5/README.md). D’autres lois sont à
l’étude.

**Ce qu’accomplit la loi de référence.** Ses
[exécutions](model/candidate_laws/reciprocal_seam_v5/cloud/RESULTS.md) font une
comparaison sur chaque contact inscrit et laissent quelques paires strictes sans
réparation. Tout ordre de service donne les mêmes registres, chaque journal est une
boule de contacts, et les observateurs partagent un même ordre causal et
reconstruisent, à partir de leurs journaux, des boules de coordonnées emboîtées. Les
journaux portent les charges de départ, si bien que ces résultats valent pour toute
règle de réparation. Quand la pièce équitable est enregistrée, les stocks se
déplacent selon une marche aléatoire classique, et le champ d’un lien ne change que
là où une charge le traverse
([loi](model/candidate_laws/reciprocal_seam_v5/SPEC.md#primary)). Parmi les
excitations durables, nous ne détectons pas le spectre de particules mesuré.

**Ce que supposent les reconstructions.**

- Le champ quantique 2+1D d’une parcelle est démontré pour un pas de champ déclaré
  sur l’écran, quantifié et pris dans son état fondamental. Les registres de la loi
  de référence ne portent pas ce pas.
- Le champ 3+1D dans la boule de chaque observateur est construit sur ce champ de
  parcelle.
- L’espace de de Sitter est démontré étant donnés une règle et une horloge. Sur la
  loi de référence, une boule se lit comme de Sitter sous trois étalonnages énoncés,
  sur des continuations préparées.
- L’équation d’Einstein découle d’un bilan de l’entropie et de l’aire lu dans dix
  référentiels. La loi de référence montre ce bilan au centre d’une boule avec un
  lecteur étalonné, et les lectures avec des règles et des horloges libres sont
  ouvertes.

1. **La loi de réparation exacte** : de nouvelles lois et des lois modifiées, la
   relaxation jusqu’à ce qu’il ne reste rien à réparer, chaque réparation inscrite
   dans les journaux des observateurs, un canal de registres qui porte le pas de
   champ libre, le bilan de l’entropie et de l’aire lu avec des règles et des
   horloges libres, et les boucles et les flux qui sélectionnent la forme globale du
   groupe de jauge. La
   [fiche d’évaluation](model/candidate_laws/reciprocal_seam_v5/SCORECARD.md) montre ce
   que la loi de référence satisfait.
2. **Des prédictions qui diffèrent** : ce que font les champs reconstruits là où la
   relativité générale et le Modèle standard disent autre chose, fixé avant les données.
3. **Le spectre des particules** : trouver l’électron, les quarks, le photon et le
   reste du spectre mesuré parmi les excitations que reconstruisent les observateurs
   d’une loi.
4. **[OpenWave](https://github.com/openwave-labs/openwave)** : un simulateur à code source
   ouvert qui soumet tous les modèles de physique fondamentale aux mêmes 31 tests. Notre
   [autoévaluation](https://floatingpragma.ai/experiments/reciprocal-seam-openwave.html)
   renvoie à l’expérience qui justifie chaque note.

## Où se trouve quoi

| Chemin | Contenu |
| --- | --- |
| [model/](model/README.md) | La loi de la couture réciproque, ses registres et les expériences |
| [paper/](paper/README.md), [flagship/](flagship/), [extra/](extra/README.md), [cosmology/](cosmology/) | Les articles |
| [Lean/](Lean/) | Les preuves vérifiées par machine |
| [code/](code/README.md) | Les calculs qui accompagnent les articles |
| [docs/](docs/README.md) | La base, les termes et le registre des observables |
| [book/](book/) | Le livre |

## Contribuer

Les contributions les plus précieuses sont une expérience qui mesure l’un des derniers
maillons sur les registres mêmes de la loi, une preuve plus courte, et un échec montré
sur les registres des observateurs. Les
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
