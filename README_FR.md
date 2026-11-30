# Holographie des parcelles d’observateur

**OPH propose que l’Univers soit ce sur quoi ses observateurs s’accordent, et construit cette idée comme un programme que l’on peut exécuter.**

<p align="center">
  <img src="assets/oph-schematic.png" alt="Schéma de la holographie des parcelles d’observateur. Des observateurs primitifs sur un support icosaédrique lisent, enregistrent et agissent. Des parcelles d’observateur qui se recouvrent sur un écran holographique s’accordent sur des registres partagés, qui deviennent des faits partagés. De l’intérieur, une parcelle encode toute une histoire : un espace-temps émergent à trois dimensions d’espace et une de temps, où la gravitation apparaît comme géométrie." width="100%">
</p>
<p align="center"><b><a href="https://status.floatingpragma.ai/">État de la recherche (en anglais)</a> · <a href="https://philpapers.org/rec/MUEFOC">Article de synthèse</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Ensemble des articles</a> · <a href="https://oph-book.floatingpragma.ai/">Livre</a> · <a href="https://floatingpragma.ai/faq/">FAQ sur la réalité (en anglais)</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Carnet</a> · <a href="https://floatingpragma.ai/oph/simulation">Simulation</a> · <a href="Lean/">Bibliothèque Lean</a> · <a href="REPRODUCE.md">Reproduire</a></b></p>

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

## Axe de recherche

Le matériel du modèle est fixe : une sphère de cellules échosaédriques, où
chaque cellule est un observateur et ses douze ports sont ses interfaces. La
pièce ouverte est la loi de réparation, la règle locale qu’un observateur
suit quand ses registres divergent de ceux d’un voisin. Notre recherche est
une série d’expériences qui mettent les lois de réparation candidates à
l’épreuve. Chacune prépare quelque chose sur la sphère, laisse la loi
tourner, puis regarde ce que les observateurs simulés lisent sur leurs propres
détecteurs et s’ils sont d’accord.

Deux lois s’affrontent sur le même support. [Interval Echo](model/candidate_laws/interval_echo/README.md)
est le candidat principal, et la [loi de Mamenas-Visser](model/candidate_laws/mamenas_visser/README.md),
trouvée par Piotr Mamenas et Maarten Visser, est sa concurrente proche. Chaque
loi a son [tableau d’évaluation](model/candidate_laws/CANDIDATE.md) face aux
[critères communs](model/evaluation/SCORECARD.md), la
[page d’état de la recherche](https://status.floatingpragma.ai/) liste chaque
observable que l’OPH doit reproduire, et les lois s’affrontent aussi sur
[OpenWave](https://github.com/openwave-labs/openwave), une plateforme ouverte
qui fait tourner des modèles candidats côte à côte.

## Ce que trouvent les observateurs

Les observateurs du modèle vivent à l’intérieur d’un calcul. Ses ports,
coutures et cellules sont du matériel, et ils ne sont pas de l’espace.
L’espace, le temps, les champs et les particules sont la façon dont les
observateurs décrivent les registres sur lesquels ils s’accordent, et cette
description ressemble beaucoup à notre monde.

- **Un continuum 3+1D.** Les observateurs reconstruisent trois directions de
  l’espace à partir des horloges et des détecteurs de stations qu’ils ne
  peuvent pas distinguer par leur nom. En affinant l’acheminement de leurs
  signaux, on obtient un continuum plat de trois dimensions d’espace et une de
  temps où des ondes libres se propagent, et la bibliothèque de théorèmes
  montre que les lectures des observateurs admettent une description
  relativiste en 3+1D.
  [Carte et théorème du continuum](model/experiments/seam_program/CLOCKED_FIELD.md)
- **Des particules qui tiennent.** Une paire de charges écrite sur une couture
  reste une paire, avec une probabilité qu’un théorème borne sur des sphères de
  toute taille, et elle voyage de couture en couture. La même loi sans
  l’énergie d’accord la perd. Les responsables d’OpenWave ont accordé au
  candidat principal un crédit partiel pour la stabilité des particules.
- **Un candidat pour le photon.** Une charge garée sur une cellule change ce
  qu’enregistre une sonde à plusieurs cellules de distance, et la charge
  opposée inverse la réponse. Si l’on coupe le champ entre les deux, l’effet
  disparaît. Les sondes trouvent une seule composante oscillante à la plus
  basse fréquence, et l’énergie libérée à la source atteint des récepteurs
  lointains qui restent muets sans elle.
  [Recherche du photon](model/candidate_laws/interval_echo/openwave/photon_identity/README.md)
- **L’électron et ses cousins plus lourds.** Envoyez une unité de charge avec
  son spin autour d’un anneau en interaction : deux récepteurs de l’autre côté
  lisent le signe de la charge et le spin, intriqué avec une référence que
  l’émetteur a gardée. Dans la construction de champ des leptons chargés, des
  observateurs dont les repères sont calibrés différemment s’accordent sur le
  fait qu’une même préparation contient trois lignes chargées distinctes, une
  par famille.
  [Électron sur un anneau](model/candidate_laws/interval_echo/openwave/electron_field/lepton_family/theorem_interfaces/interacting_chain/independent/README.md)
  · [Trois familles chargées](model/candidate_laws/interval_echo/openwave/electron_field/lepton_family/face_frame/README.md)
- **Des ondes prévisibles.** Un changement d’orientation des paires de ports
  chargées voyage de cellule en cellule. Deux mesures locales de couplage
  prédisent ses fréquences, et sur trois plateaux réservés chaque profil
  spatial mesuré a passé son test.
  [Expérience](model/candidate_laws/interval_echo/openwave/submission/row_30_confirmation/README.md)
- **Manipuler les forces du Modèle standard.** Sur un système préparé à cinq
  niveaux, changer l’ordre de deux opérations de port change ce que voient les
  récepteurs, et les fréquences mesurées suivent le calcul de jauge.
  [Registres de détecteur et preuve](model/experiments/interval_echo_gauge/port_phases/README.md)
- **La chaleur à partir des fluctuations.** L’énergie qui va et vient entre
  quatre petits registres à température égale prédit combien de chaleur
  circule une fois qu’une extrémité est réchauffée. Inverser la différence de
  température donne la réponse prédite.
  [Mesures](model/experiments/interval_echo_consensus/refinement_cooling/dimer_band/heat_transport/README.md)
- **La gravité.** Dans une simulation où la gravité d’Einstein est intégrée,
  les observateurs se calibrent sur un champ quantique et prédisent ce que
  lisent un radar et un mesureur d’aire pour un second. Des bras de marée
  distinguent les deux polarisations d’une onde gravitationnelle.
  [Expérience radar](code/matched_einstein_limit/quantum_scalar_radar/README.md)
  · [Recherche du graviton](model/candidate_laws/interval_echo/openwave/graviton_identity/README.md)

Le [registre des preuves](model/evaluation/EVIDENCE.md#full-premise-register)
indique quelles prémisses des théorèmes finis chaque candidat remplit.

## L’hypothèse exécutable

Le [modèle exécutable](model/candidate_laws/contrast_memory_spherical_v1/README.md), A-contrast-memory-spherical-v1, place de petits
observateurs sur les ports de cellules icosaédriques. Deux voisins comparent
leurs charges par une mémoire privée sur la couture qu’ils partagent ; un
échange cohérent les fait circuler, et l’accord abaisse l’énergie. La loi,
son couplage et la préparation sont fixés avant l’exécution. Les lecteurs
conservent chaque résultat, y compris le résultat « aucune paire », et chaque
observateur compte ses propres événements : aucune horloge commune n’est
utilisée. Les théorèmes démontrés sur d’autres constructions gardent leurs
hypothèses, et leur transfert au modèle exige une identification démontrée.

L’[hypothèse](docs/OPH_EXECUTABLE_HYPOTHESIS.md) dit ce qui
compterait comme un succès : les registres des observateurs du modèle doivent
reproduire ce que mesurent les observateurs de notre monde.

## Ce qui en sort

Sous des prémisses énoncées, la bibliothèque de théorèmes et les constructions
finies donnent :

- **L’espace-temps et les champs comme descriptions effectives.** Avec un intervalle radial, une évolution hyperbolique et une préparation
  spécifiés, un champ scalaire libre sur une métrique lorentzienne lisse de
  dimension (1+3) approche les prédictions pour tout ensemble fini fixé de
  lectures admissibles sur une durée bornée. Obtenir la géométrie et sa
  réponse gravitationnelle à partir de la seule dynamique reste ouvert.
- **Accord et registres stables.** Sous des conditions explicites de
  terminaison et de cohérence, les réparations locales atteignent un même
  résultat public quel que soit leur ordre.
  Dans une simulation Interval Echo à 240 ports, deux ordres opposés ont
  chacun produit 74 réparations et atteint le même déséquilibre minimal.
  Les adresses des écritures peuvent différer. [Comptages des observateurs](model/experiments/interval_echo_consensus/routed_counts/).
  [Article sur le consensus](paper/reality_as_consensus_protocol.pdf).
- **Les règles de la mesure quantique.** Les registres achevés obéissent à la
  règle de Born, à la mesure répétable et à la borne de Tsirelson sur les
  corrélations de Bell, avec un état qui l’atteint.
  [Algèbres finies d’événements quantiques](extra/machine_checked_finite_event_algebras.pdf).
- **Les forces du Modèle standard.** Sous des prémisses énoncées de réponse
  réversible complète et de transport entre observateurs, l’algèbre de réponse
  à douze ports a le type de Lie de jauge du Modèle standard, et les phases des
  ports réalisent le groupe global.
  [Dérivation de la jauge](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf).
- **Quarks et leptons.** Les défauts que laisse la réparation portent
  exactement les six classes de centre des particules du Modèle standard, et
  chaque génération sort avec les charges observées : trois couleurs de quarks
  up et down, l’électron et son neutrino. Une représentation de matière
  spécifiée donne une génération sans anomalie.
- **Thermodynamique.** Des théorèmes finis de réparation donnent une inégalité
  de Clausius, des relations de fluctuation et une inégalité de Landauer
  informationnelle. La réparation de couture à pièce équitable est un
  rééchantillonnage conditionnel exact : l’entropie ne baisse jamais sur les
  populations binaires, tandis que la bande complète garde chaque bit.
  [Récit thermodynamique](paper/observers_are_all_you_need.pdf).
- **Gravitation.** Un bilan réalisé des registres donne l’équation d’Einstein.
  [Espace-temps et dynamique d’Einstein](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf).

## Lancer l’observateur

Depuis la racine du dépôt, avec Python 3.11 ou plus récent :

```sh
python3 -m model                          # le candidat principal face à ses résultats conservés
python3 -m model run --law scalar_channel # un autre candidat sur le même support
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
  énonce A-contrast-memory-spherical-v1, démontre son théorème de liaison et rapporte les
  registres dont ses observateurs conviennent.
- **La bibliothèque de théorèmes** contient les preuves longues, du
  [consensus](paper/reality_as_consensus_protocol.pdf) et des
  [observateurs et registres](paper/observers_are_all_you_need.pdf) jusqu’à
  l’[espace-temps et la dynamique d’Einstein](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)
  et aux [particules](paper/deriving_the_particle_zoo_from_observer_consistency.pdf).
  L’[index des articles](paper/README.md) et l’[ensemble des articles](docs/PAPER_SET.md)
  donnent chaque article et son rôle.
- **Les articles compagnons** portent des résultats ciblés. Le programme de capacité demande si la capacité
  publique attribuée à l’Univers s’accorde avec celle reconstruite depuis
  l’intérieur. Ces calculs de constantes, comme celui de la structure fine,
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
un clone propre. Le vérificateur du modèle recalcule A-contrast-memory-spherical-v1 et ses résultats ;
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
[simulation.floatingpragma.io](https://simulation.floatingpragma.io/) sont
les introductions les plus accessibles.

## Contribuer

La tâche consiste à faire que la même loi et ses instruments
fournissent la physique effective : l’horloge de l’observateur, son interprétation
spatiale et ses mesures de champ sur les mêmes histoires, comparées à des
observations indépendantes. Les
contributions doivent résoudre une connexion nommée ou révéler un défaut du
modèle ; la [spécification d’A-contrast-memory-spherical-v1](model/candidate_laws/contrast_memory_spherical_v1/SPEC.md) et les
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
