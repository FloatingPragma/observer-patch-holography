# A hot source reaches the held pickup when the SWAP output carries material

On 16 held replays of the level-202 return circuit, the ordinary gateway gives the same pickup law for sharp cold and hot source releases two calibrated rungs apart. Mirror phases can change the adjacent raw gain, and the receiver's own reserve pays that gain exactly. A supplied continuation of the retained SWAP material carries hot source work with probabilities **1/2** at the adjacent pickup and **1/128** at the independently ranged opposite pickup. Each contact is necessary on the tested single-pass route. The receiver uses its own material and reserve alone. [Design](DESIGN.md) · [Recorded counts](records.json)

## The ordinary count does not convey the tested source heat

The replays of row 7,961,447 port 10 reproduce 29,760 archived comparison bits and 2,880 terminal bits on the enrolled return circuit. The controlled source substitutes rung 0 or 2, or an equal superposition of these rungs with relative phase (+i) or (-i), at each held appointment. A local Ramsey reading commissioned at the source gives a gap of (0.27918pm0.00396) radians per reference turn at the stated 99% simultaneous coverage. The independently prepared sharp energy banks place all 1,048,576 hot copies at rung 2 and all cold copies at rung 0. Separate phase banks distinguish the two mirrors perfectly on this simulated analyzer. Their mean energies agree within counting uncertainty. The archive certifies the dated ordinary preparations. The hot, cold, mirror and material-continuation trials are new controlled readouts. [Archive and enrollment](../../row_11/large_slice/boson_search/closed_return/README.md)

The registered comparison posts an eight-shot count using the squared overlap. The sharp hot and cold source rays are complex conjugate up to phase, and the held adjacent comparison preparations are real in the same local chart. Their squared overlaps agree, hence all nine count probabilities and the ordinary receiver law agree. The mirrors have equal rung populations and can still change the counts and raw gain. For every count and source arm, the ordinary product turn keeps the measured sum of outgoing material and reserve equal to the corresponding incoming sum. Corrected material gain is zero on every supported word. At the opposite address ordinary active material components do not join. The certified passive crossings give identity for all nine count classes. [Finite comparison and work implications](SourceHeat.lean) · [Ordinary triangle-order control](../ordinary_loop_pickup/README.md)

## Retained material transfers the same two-rung increment at both ranges

The supplied apparatus uses matched clear three-rung preparations along the same contacts, with the receiver and all intermediate ports initially cold. Independent adjacent-gap calibrations on the four owners give readings from 0.72855 to 0.73229 radians per reference turn, each with 99% simultaneous half-width 0.00785. The supplied switches align the local dial charts and exchange equally numbered rungs. Summing both sharp SWAP comparison branches while withholding their signs gives an equal mixture of direct and exchanged outputs. A rung arriving at a fresh cold contact therefore advances with probability 1/2. Standalone contact meters independently verify this chance. The last local turn uses the corresponding held date's ordinary native count and its own energy store. The same reserve accounting preserves the received increment for every possible final count. [Staged apparatus and local calibration counts](records.json)

| Held pickup | Keyed half-return offers | Marker half-return mean, outward / reciprocal | Hot corrected receipt, two stations | Exact hot / each mirror |
| --- | ---: | ---: | ---: | ---: |
| Adjacent row 7,961,450 port 8 | 1 | 2.00031 / 2.00568 | 50.00525% / 50.00020% | 1/2 / 1/4 |
| Opposite row 7,961,437 port 0 | 7 | 13.98643 / 13.99634 | 0.78045% / 0.78391% | 1/128 / 1/256 |

Each station contributes 16,777,216 launches per arm and pickup. A cold release gives zero corrected arrivals. Either mirror can deliver the two-rung increment with half the hot probability, since each has an independently measured half population in the hot rung. Withholding both endpoint reports and all comparison signs preserves these probabilities. Cutting any one contact suppresses the hot arrival exactly, including both passive carrier crossings on the long route. All cut-control banks record zero corrected arrivals. [Finite arrival and cut theorems](SourceHeat.lean) · [Independent range protocols](../relay_cut/README.md)

This directly establishes phase-even source-linked work for the supplied single-pass material channel. The same observer records establish the limits of ordinary count-controlled delivery on these preparations. The full electric row still needs a native material or field coupling for this effect, a certified elementary charged source and a physical range calibration. The offer counts bound appointments on this route.

From the RER root, verify the receipt and finite implications.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_20.phase_even_work_pickup
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_20/phase_even_work_pickup/SourceHeat.lean)
```
