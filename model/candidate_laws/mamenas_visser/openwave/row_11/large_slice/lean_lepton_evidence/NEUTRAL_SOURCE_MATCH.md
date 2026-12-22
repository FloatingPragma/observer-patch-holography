# Does the weighed neutral decay source occur in the 10M history?

The OW-09 experiment weighs a neutral product released from an upper circular donor into an axial host. Three weak-source calibrations and one strong reference are measured on that prepared apparatus. We used its two stations’ independent standing-phase intervals to search the original 10M bookings for those source clocks. We also tested the signed donor polarization that the same-source theorem consumes. [Source preparation and measured inertia](../../../row_09/weak_inertia/DESIGN.md) · [Finite inertia implication](../../../row_09/weak_inertia/WeakInertia.lean) · [Executable search](neutral_source_match.py) · [Numeric receipt](neutral-source-match.json)

## Single bookings across the cut

Each booking posts the negative-sign count from eight comparisons. For count $k$, the squared contrast is `min(2, k/2)`. The complete menu is 0, 0.5, 1, 1.5 and 2. The weak calibrations require squared contrasts near 0.22879, 0.05958 and 0.01506. Every interval reported by either station lies strictly between zero and 0.5. The evaluated 1,296 ordered port-pair and count combinations include every service in the run. Their clear-sector rotations yield adjacent phase gaps of zero or at least 0.25592454 radians, up to numerical precision. All three weak standing-phase intervals lie below this first positive gap. The strong control on seam (0,1) does reproduce its measured 0.88043671-radian phase at the allowed squared contrast 2. This rules out a direct reuse of the three weak **single-booking** calibrations on the ordinary archive. [Eight-shot archive protocol](../../../../../../../docs/research/LSS202_DATA.md#1000-sweep-archive) · [Native setting rule](../../../../../../experiments/mamenas_visser_formation/reference.py)

## Could multiple bookings reproduce the measured phase?

The center has two passive clear gateways with a calibrated common chart and an independently recorded reciprocal bank at the neighbour. For each link we checked every interval with endpoints at sweeps 0 through 1,000, where 0 denotes the launch. We reconstructed the registered rotations from the original banks. The two stations’ original 72,000 terminal bits across the center and its two neighbours reproduce the corresponding analyzer probabilities and registered draws. For endpoint frames $F_i,F_j$ the net phase is the principal rotation angle of $F_j F_i^T$. The counted window must lie inside **both** bench stations’ intervals. Matching these integrated phases tests a possible same-clock readout. It does not convert the angles into masses or one-step frequencies. [Original overlap instrument](../port_overlap_records.py) · [Archive and clock verification](../center_lines.py)

| Prepared weak phase, rad | Center-side matches | Neighbour-side matches | Same link and same interval at both endpoints |
| --- | ---: | ---: | ---: |
| ≈0.2500 | 6 | 5 | 0 |
| ≈0.1250 | 0 | 2 | 0 |
| ≈0.0625 | 0 | 1 | 0 |

There are 1,001,000 link intervals, 500,500 on each link. They overlap and were searched with the targets known. The earliest center-side match is port 3 from the end of sweep 17 through sweep 233. Observers’ booked rotations give 0.2498114122 radians there, 1.7315006566 radians at peer 7,940,506/0, and 793.40869097 elapsed center reference visits. None of the individually matching windows supplies the same standing-phase calibration on the two ends of either tested link. Unequal local energies, different delays, other locations and other reference maps define different tests.

## What the signed donor meter would read

The archived preparation aligns each sharp sector on a real linear polarization. Every one of the 1,296 possible booked rotations is real and orthogonal on each sector. Thus each sequence selected by the public sign record takes a real launch to a real vector $x$. A source clock's nondegenerate upper circular direction $f$ and lower circular direction $f^*$ are conjugate. For a real $x$ the two level-reader probabilities are identical,  $|f^\dagger x|^2=|(f^*)^\dagger x|^2\leq 1/2$. This also holds for classical mixtures of the native histories. Each of the six center phase matches gives zero signed imbalance. At the earliest match the read probabilities are 0.49947235 on each side. A prepared upper circular donor in the positive control gives 1 and 0. These are predictions for a calibrated signed measurement applied to the recorded construction. The archive's ordinary linear readers did not perform that intervention.

A single positive level click can occur on a real donor. Retaining such a projective outcome prepares a different conditional specimen and would require recording the selection and following its actual release. Here the archived input and the computed signed measurements exclude treating the unconditioned local donor as the pure OW-09 source. The prepared neutral product keeps its finite current and inertia result. A neutrino-flavour assignment on the cut needs an independently tagged charged-current production or absorption record on the same released excitation. [OPH particle theorem and physical flavour premises](../../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex) · [Particle Data Group review of flavour detection](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-neutrino-mixing.pdf)

## A retained source at the first phase-matched address

We also tested whether the native stocks at center port 3 and peer 7,940,506/0 can supply a neutral orbital transfer **when observers add the missing preparation and keep the comparison specimen**. Replaying to the end of sweep 17, the probability to herald the center's upper circular direction is 0.49947235. On the separate receiving stock the probability to herald the axial host of the same chart is 0.14094079. The chart was chosen retrospectively from the integrated phase ending at sweep 233. The independent local draws give 0.07039603 joint acceptance, including all refusals on the original denominator.

On this antipodal gateway every booked endpoint rotation is the identity. For orthogonal upper and axial inputs, each retained SWAP sign has a joint probability of 1/4 for detecting the cooled donor and the upper orbital at the receiver. Both ends keep their clear sector labels. The selected transfer therefore occurs with exact probability 1/2 conditional on both preparations, or **0.03519801 per original start** in this diagnostic. Ordinary separate delivery and the two-axial-host blank both give zero for that transition. When the peer uses its independently reconstructed clock, the arriving upper orbital gives probabilities 0.15654, 0.47822 and 0.36524 on its negative, axial and positive levels. It is sharp in the common prepared chart and distributed across the peer's own levels.

These are finite instrument calculations on copies of the archived preparations. They demonstrate where a receiver can acquire a neutral orbital on this geometry. The extra measurements, retained sign, flight inertia and physical charged-current tags are distinct premises. The ordinary archive contains no such heralded event record. [Retained source comparison](../../../row_09/weak_inertia/__main__.py) · [Diagnostic calculation and controls](neutral_source_match.py)

From the RER root, replay the checked-in observer extracts and reference banks.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lean_lepton_evidence.neutral_source_match
~~~
