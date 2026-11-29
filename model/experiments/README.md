# Experiments

An experiment is a program that observers run with a candidate law on the fixed carrier: a preparation, the
instruments that read it, and sometimes an extended construction with registers or couplings of its own. Each
experiment declares what it supplies. The results are statements about that construction; they enter the
evaluation of a candidate only through the evidence the candidate cites.

| Experiment | Law | What it asks |
| --- | --- | --- |
| [Observer defect catalogue](interval_echo_defect_catalogue/README.md) | Interval Echo and its contrast-memory sector | Which local shapes survive exchange, which modes stay confined, and which moving defects can observers distinguish by repair cost, recoil and position? |
| [Mamenas-Visser seam and observer clock](mamenas_visser/README.md) | Mamenas-Visser law and the Interval Echo tick source | Can a measured seam contrast predict a detector click, and does a separately read phase hand follow the accepted tick history? |
| [Protected sector defect catalogue](mamenas_visser_defect_catalogue/README.md) | Mamenas-Visser law | Which sector shapes can observers distinguish and can an addressed seam carry a defect or its phase to the receiver? |
| [Particle formation on spherical screens](mamenas_visser_formation/README.md) | Mamenas-Visser law | At which ports do two readers repeatedly detect a polarization change, and how do those readings depend on the defect shape and the neighboring observer's history? |
| [Local observer atlas](../candidate_laws/mamenas_visser/openwave/observer_atlas/README.md) | Mamenas-Visser law | Which shared readings connect defect shapes to particle candidates, and which measurements would identify a force? |
| [Particle-family measurements and repair effort](mamenas_visser_family_measurements/README.md) | Mamenas-Visser law | Which source, propagation and breakup records distinguish the six families, and when can repair readings predict a measured mass? |
| [Observer particle catalogue](mamenas_visser_defect_catalogue/observer_catalogue/README.md) · [Closest candidates by particle name](mamenas_visser_defect_catalogue/particle_search/FIELD_CANDIDATES.md) | Mamenas-Visser law | Which single-port and joint records survive release, and which resemble photons, nucleons and the other particle targets? |
| [Defects, field excitations and Standard Model particles](mamenas_visser_defect_catalogue/particle_search/README.md) | Mamenas-Visser law | Which defect can enter a clocked relativistic field, and which colour, mass and transfer records distinguish the 17 particle hypotheses? |
| [Accepted ticks, scalar field and modular time](mamenas_visser/CLOCK_FIELD.md) | Interval Echo and Mamenas-Visser law | Which field readings improve under synchronized service, and which reference measurements align the two clocks with one modular parameter? |
| [material_inertia](material_inertia/README.md) | contrast-memory reference | what one measured binding energy predicts about the motion of clusters, and whether their rest energy and inertia share one dictionary |
| [interval_echo_clock](interval_echo_clock/README.md) | Interval Echo | two material hands at a local reunion, with raw and accepted repair-event controls |
| [interval_echo_optics](interval_echo_optics/README.md) | Interval Echo | held journeys along three physical home links per board and the paired interval-capacity control |
| [interval_echo_space](interval_echo_space/README.md) | Interval Echo and its shared contrast sector | three local response components transmitted to neighbouring patches, and clock and pulse tests of a three-dimensional chart at held stations |
| [interval_echo_encounter](interval_echo_encounter/README.md) | Interval Echo and its shared contrast sector | pair formation and confinement, phase-sensitive bound-pair transfer between patches, a local read of the interaction sign, and excess and vacancy records on a common background |
| [interval_echo_consensus](interval_echo_consensus/README.md) | Interval Echo | strict intercell arbitration, a local phase read, asynchronous convergence across a complete screen, and a [record-generated binary pair interaction](interval_echo_consensus/README.md#what-fixes-the-binary-interaction) with an all-time adjacency bound |
| [observable_priority](observable_priority/README.md) | Interval Echo | which incident priorities addressed repairs reveal, and how many boundary decisions a cell needs for exact replay |
| [interval_echo_gauge](interval_echo_gauge/README.md) | Interval Echo | which covering-group elements the guarded bound-pair currents distinguish |
| [interval_echo_null_balance](interval_echo_null_balance/README.md) | Interval Echo | how much of a patch's measured energy change comes through each physical gateway |
| [interval_echo_einstein_station](interval_echo_einstein_station/README.md) | Interval Echo | which local perturbations change interior entropy at fixed cut state, and whether the pair's regional modular charge predicts its energy |
| [interval_echo_angular](interval_echo_angular/README.md) | Interval Echo | which sets of measured port directions could support tensor reconstruction in a calibrated observer frame |
| [contrast_clock](contrast_clock/README.md) | contrast-memory reference | a fixed program of seam events and two readings under one time-independent law; its clock register is a sequencer of the computation |
| [seam_program](seam_program/README.md) | Interval Echo and its shared contrast sector | a routed scalar field, its material-clock continuum limit and rest spectrum, and measured loss of the marked encoding during free release |
| [cage](cage/README.md) | scalar channel | an object held on a ring of four seams: its theorems, its two operators as words on registers, and three experiments read from counts |
| [contact](contact/README.md) | contrast-memory and scalar channel | a coupling of the contrast square of the contrast-memory reference to the scalar occupation with a supplied coefficient; collar and fuel readings, a mobile pair, six-station ranging |
| [mobile_memory](mobile_memory/README.md) | contrast-memory and scalar channel | mobile charges of two signs, the bound pair and a written cage link on one carrier; speed and clock tests |
| [radiative_repair](radiative_repair/README.md) | carrier only | two opposite charges that convert into a pair of neutral quanta, with a law of its own on the ports of the carrier |
| [refinement_spectrum](refinement_spectrum/README.md) | scalar channel hop | a four-child register attached to the scalar hop; rest frequencies and the ratios of successive ones |

Every experiment runs from the repository root with `python -B -O -m model.experiments.<name>` and is tested by
`python -m pytest -q model/experiments/<name>`.
