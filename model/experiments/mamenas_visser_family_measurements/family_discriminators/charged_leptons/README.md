# Do three charged energy lines identify three particles?

Two observers counted the same Mamenas–Visser turns on the same charged preparation. When they deferred the address comparison, they resolved **two frequencies**. When they committed an address-equality flag after every turn, they resolved **three**. Their independent measurements of the native circular rotation and the address selector predicted every tested complex transfer in both experiments. The appearance of three charged lines therefore has a sufficient explanation within one material source and its measurement circuit. The three successful-return frequencies are valid observables of that circuit. [Frozen test](PROTOCOL.md) · [Detector counts](results.json)

| Level 13, identical native service | Resolved frequencies from the trace | Smallest singular value, observer A / B | Middle-tag signed frequency A / B, radians per chart time |
| --- | ---: | ---: | ---: |
| Defer all address checks | 2 | 0.000038 / 0.000078 | Two-line return on a generic single address |
| Commit equality each turn | 3 | 0.07932 / 0.07945 | 0.040383 / 0.040383 |
| Commit equality every 64 turns | 3 | 0.05171 / 0.05172 | 0.037497 / 0.037497 |
| Commit equality every 512 turns | 2 at this sampling sensitivity | 0.000098 / 0.000215 | −0.003585 / −0.003585 |

The simultaneous uncertainty for a singular value is 0.00284. An instrument calibration with three independent and equally bright return phases gave three resolved lines at both stations. At cadence 512 the separate address readers resolve three signed frequencies from individual tagged launches. Their combined trace has insufficient sensitivity to resolve all three in the five prescribed samples. The negative sign records the chosen principal phase of the 512-turn block. The held level-12 source gave the same rank decisions at every cadence. [All spectral and reference readings](results.json)

## Finite implication and its measurement

On the positive circular service branch write u for the circular-to-axial relative turn and P for the rank-one projector onto the address selector. The compiled 9 × 9 service restricted to that branch gives U = I − P + uP. Complementarity of the two projector ranges gives Uⁿ = I − P + uⁿP at every accepted time. The two-dimensional complement has a stationary phase. The normalized uncommitted trace is (2 + uⁿ)/3, with at most two independent time dependences. Every measured matrix Uⁿ − I has at most one nonzero singular value in this construction. At 1,024 turns the level-13 readers found leading singular values 1.01337 and 1.01346. The other four estimates across those two banks are below 0.00027. [Finite projector-power and trace recurrence proofs](AddressSpectrum.lean)

If the observers instead keep successes of an address-equality check after b turns without reading which tag was present, the successful operator is diagonal. Its j-th entry is 1 + pⱼ(uᵇ − 1), with pⱼ the separately measured probability of tag j. Repeating this measurement T/b times raises that entry to the corresponding power. Terminal quadratures retain every refused or unmatched event in their denominator. A commit changes subsequent interference. Merely changing the laboratory phase convention produces the same amplitudes in the transported detector frame. A separate physical phase plate on the active path changes the readings. Both observers measured the axial pilot near (0.7071, 0.7071) for this plate and near (1, 0) on the recharted circuit. At cadence 64 it moved the middle-tag host-referenced standing line from 0.037497 to **0.036631** at both stations. This is a change of measured energy even after comparing to the matched axial material host. [Complete gate and independent selector tomography](detector.py)

The stations measured the real and imaginary parts of the addressed transfers at 1,024 and 3,072 turns, including every input-output pair. They also measured the three diagonal returns at 0, 2,048 and 4,096 turns. The five normalized traces form a 3 × 3 Hankel matrix of consecutive samples. A trace made from two complex exponentials has rank at most two. Each of the nine entries has complex uncertainty at most √2 times the signed quadrature radius. The resulting operator-norm bound gives the singular-value tolerance in the table. Counts cannot exclude arbitrarily faint or nearly coincident poles. The full-transfer identity establishes the exact statement on this specified source. The independent finite data establish how much of that distinction the two observers can actually resolve. [Statistical readout and clocks](PROTOCOL.md)

## The same converted particles under spatial and electric probes

Two balanced charged-tag pulses separated by 1,024 native turns gave strong phase dependence on every tested pair. With equality each turn, the three level-13 fringes measured 0.9931–0.9967. Recording which tag arrived before the second pulse reduced all three below 0.00018. The supplied converter thus reads genuine relative phases of the conditioned tags. Its clicks alone can be reproduced by coherent addresses on one source.

On independent launches the stations also read the terminal tag jointly with a loop pointer. In **every converted cohort** at both levels, five native 72-degree material rotations gave a positive full-turn pointer with a simultaneous lower bound above 0.9990. The supplied spin lift gave the opposite sign. A supplied charge −1 electromagnetic link gave opposite Y responses near ∓0.8660 under reversed flux, and both stations' zero-flux intervals contained zero. These records specify the degree of freedom carrying each measured property. The source's native spatial action returns an integer-rotation sign. The chosen spinor and electric link give the charged-spinor records. [Coincidence protocol](COINCIDENCE_PROTOCOL.md) · [Spatial rotation and spin-lift construction](../../electron_prediction/identity/__main__.py)

The previous electron, muon and tau roles retain their conditional energy and recoil results on the named preparations. The cadence comparison finds that the three lines can be produced without three intrinsic masses in the uncommitted source. Attaching the Standard Model identities requires a spin-half charged excitation with its own species-selective currents and a propagation mass that agrees across equivalent physical measurements. No physical mass sets a parameter in this test. [Charged recoil experiment](../../electron_prediction/cyclic_service/README.md) · [Cold daughter and energy-balance controls](../../family_hypotheses/charged_leptons/README.md)

Run from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.family_discriminators.charged_leptons --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/family_discriminators/charged_leptons
(cd Lean && lake env lean ../model/experiments/mamenas_visser_family_measurements/family_discriminators/charged_leptons/AddressSpectrum.lean)
~~~

