# Does a native scalar have its own clock?

On the same level-13 address history, two observers predicted **all 50** held two-triplet scalar returns from separately measured one-port rotations. When the observers exchanged the two drives halfway through an echo, the scalar returned **0.41946 and 0.41948**. Commuting constituent phases would have returned exactly 1. A different detector capable of seeing an autonomous singlet phase bounded its common value to **[−0.000029, +0.000020] rad per completed word**, conditional on the specified coherent preparation and reference. [Protocol fixed before counts](PROTOCOL.md) · [Detector records](results.json) · [Atlas entry](atlas.json)

## What the observers prepared

Cell 0 of the archived level-13 sphere supplies 84 ordered seam visits and their published one-shot signs. Ports 4 and 10 had already been identified as a matched pair. Both are in the second material triplet, and both receive exactly two nonzero native rotations per archived word. Each carries total booked squared mismatch 4 per word. The selected ports, original address order, generator labels and signs are fixed from the archive. The new experiment prepares a correlated trace tag across the two marked triplets and provides its joint analyzer. Repeating a word or crossing the arms is a controlled replay. The historical formation run recorded the source word. It did not enroll or count these trace-tagged pairs. [Source bytes](../../nucleons/archive_cell.json) · [Word decoder](../../nucleons/sphere.py) · [Original matched ports](../../rest_mass/README.md)

Both labs observed the same word on separate public clock tapes. A positive bit releases one whole word. The 32-word appointment occurred at opportunity 85 for one lab and 67 for the other. On independent replicas of each constituent, three circular sources and three axis analyzers measured its 3×3 real rotation. Their one-word angles were **0.36483/0.36487** at port 4 and **0.56927/0.56904** at port 10, with angle error at most 0.00278 rad each. These signed one-port readouts need only a sharp-sector preparation and effects within that sector. [One-port counts and bounds](results.json)

## What changes at fixed repair effort

Write A and B for the measured turns at ports 4 and 10. Each arm receives two blocks of seven words, with identical native effort and two experimental exchanges in both cases. The straight control executes the two exchanges consecutively. The crossed arm exchanges the factors between the blocks and again at the end. Both experiments therefore use the same native turn inventory and the same number of control exchanges.

| Held trace return | Lab A | Lab B |
| --- | ---: | ---: |
| Two copies of the same seven-word history, either address | 1 on all 67,108,864 trials | 1 on all 67,108,864 trials |
| Seven simultaneous differential words at ports 4 and 10 | 0.11868 [0.11848, 0.11888] | 0.11875 [0.11855, 0.11894] |
| Two straight blocks | 0.08974 [0.08957, 0.08992] | 0.08981 [0.08963, 0.08998] |
| Two crossed blocks | 0.41946 [0.41916, 0.41976] | 0.41948 [0.41918, 0.41978] |
| Crossed forecast from independent constituent readings | 0.41973 [0.40163, 0.43784] | 0.41951 [0.40141, 0.43761] |

All five matched, differential, straight and crossed settings agreed with their constituent forecasts in each lab at block lengths 1, 2, 4, 7 and 13. The larger forecast intervals propagate nine simultaneous one-port component bounds through matrix estimation and multiplication. The direct scalar counts independently distinguish the two orderings. [All held appointments](results.json)

### Finite implication

The normalized trace tag is Ω=Σⱼ|j,j⟩/√3. Each frozen sharp-sector service in the registered zero-charge law is a proper real turn. On this pair a complete word therefore acts as U⊗V. From the coefficient of each outgoing |i,i⟩, the finite identity gives the recorded amplitude and probability

$$
A_Ω = \frac13 \sum_{i,j} U_{ij}V_{ij}
     = \frac13\operatorname{Tr}(UV^{\mathsf T}),\qquad P_Ω=|A_Ω|^2.
$$

A common orthogonal turn fixes Ω. In the crossed experiment the two factors are BⁿAⁿ and AⁿBⁿ. If the constituent turns commute, they coincide and the recorded probability must be 1. The upper bounds below 0.420 in both labs therefore certify noncommutation of these seven-word blocks. The Frobenius norm of their commutator can also be read directly. For two orthogonal turns the squared distance is 6(1−AΩ), and a proper three-dimensional rotation has trace at least −1. The observed probability above 1/9 fixes the positive amplitude branch. The two labs infer commutator norms 1.45398 and 1.45395, each within [1.452, 1.456]. The full product formula predicts their scalar return from the observed matrices. On repeated fixed differential words every trace amplitude is a linear combination of products of one-port eigenphases. Expanding its absolute square gives differences of the constituent phase sums. These statements close the inference for this scalar receiver on its actual conditional product dynamics. [Finite trace and noncommutation theorems](TraceEcho.lean) · [Native channel](../../../../candidate_laws/mamenas_visser/candidate.py)

## A phase hidden from a return-probability detector

Multiplying Ω by an extra phase leaves every direct common-drive singlet return at 1. The new detector measured that possibility using a second prepared component of the same pair. For the axial unit vector u fixed by the complete one-port turn, the reference vector is proportional to the flattened traceless matrix uuᵀ−I/3. Under that same drive on both factors Ω and this reference are fixed. Their relative phase is an observable within the material. Fresh interference counts with two analyzers recover its cosine and sine.

As a control, we added a trace-selective phase of 0.17 rad after each word. The direct singlet projector and the reference-survival detector returned 1 for both native and added-phase runs. The new interference detector recovered the added phase in all four address/reader panels. Their intersection was **[0.169972, 0.170027] rad/word**. Dephasing the prepared superposition removed the measurable interference. Training stops 1, 2, 4, 8, 16 and 32 resolved a unique signed phase per word on the declared branch −π<δ<π. Fresh stops 3, 7, 13 and 25 checked every nondephased fit. The common native interval above assumes a shared rate across both matched drives. Allowing independent rates, all individual intervals still lie inside **[−0.000038, +0.000030]**. The bound applies to an extra phase relative to this traceless reference at the enrolled visibility. Lower-residue poles, a phase common to both reference and source, and additional spatially propagating fields require other measurements. [Interference counts and interval decoder](__main__.py)

## Independently rebooked native histories

Each lab also reused the sphere's address sequence with fresh independent SWAP banks on the archived sector pattern. Every local and peer stock had an isotropic marginal inside its own sharp sector. Both Ω and its fully dephased source give exactly that same one-port marginal. Native product turns preserve it at every step. Consequently the two correlated preparations have the same booking distribution even when the next setting depends on the earlier public record. The experiment applied the same realized booking history to each source and measured the one-port turns separately at those settings.

| After one live-booked word | Lab A | Lab B |
| --- | ---: | ---: |
| Coherent trace probability | 0.94910 [0.94897, 0.94924] | 0.95449 [0.95436, 0.95462] |
| Dephased trace probability | 0.31652 [0.31624, 0.31680] | 0.31819 [0.31791, 0.31847] |
| Forecast for coherent / dephased | 0.94912 / 0.31646 | 0.95453 / 0.31821 |
| Local booked effort at ports 4 / 10 | 4.06702 / 4.05420 | 3.95770 / 4.05219 |

For the dephased preparation the exact return is Σⱼ[(UᵀV)ⱼⱼ]²/9. It squares each diagonal contribution separately, removing the interference between distinct terms in the coherent preparation. This closes a constructive explanation of two clearly different scalar records under identical local marginals and identical booking histories within a lab. The archived fixed-effort comparison and these independent live bookings have different settings. [Booking and conditional detector counts](results.json)

The receiver addresses a prepared finite trace singlet with an explicitly chosen frame. A Higgs assignment still needs a propagating scalar pole and a common radial coupling to measured W and Z currents on that preparation. The earlier native scalar mismatch could remain fixed or ring near 0.4495 or 0.899 rad/tick at identical effort. The separate programmed Interval Echo scalar has its own measured gap and propagation word. [Previous native scalar frequencies](../../scalar_boson/README.md) · [Protected scalar control](../../scalar_boson/mass/README.md)

## Reproduction and uncertainty

The experiment drew 1,038 independent or conditionally independent banks. Terminal banks contain 2²⁶ trials and live SWAP banks 2¹⁶ trials. All new detector bounds share error probability at most 0.01 under the declared protocol. Binomial inversion bounds direct returns. Hoeffding bounds cover signed components and reference quadratures. Each fitted rotation lies within 0.003919 in Frobenius norm of the true turn on that event. The finite identity above bounds the error of its amplitude by the sum of factor errors divided by √3, and probability error by twice that quantity. All headline intervals are rounded outwards. [Numerical tests](test_scalar_hypotheses.py) · [Experiment](__main__.py)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.family_hypotheses.scalar_boson --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -W error model/experiments/mamenas_visser_family_measurements/family_hypotheses/scalar_boson/test_scalar_hypotheses.py
(cd Lean && lake env lean ../model/experiments/mamenas_visser_family_measurements/family_hypotheses/scalar_boson/TraceEcho.lean)
~~~
