# Can a stationary colour return measure a string tension?

**OW-22 stays Open.** At 17 of 21 registered separations, the existing time-ordered colour return violates a necessary inequality for a static-source Euclidean transfer. A new experiment using a balanced menu of real native turns produces a positive transfer. Its ground decay is 0.10643653 per visit with independent background comparisons and zero with entangled background comparisons. The one-end booking rate is identical. Both rates are independent of separation. A measured slope appears when the apparatus supplies one additional clock per intervening hop and holding visit. [Original contour](../wilson_contour/README.md) · [New records](RECORDS.json) · [Independent reduction](headline.py)

**Scope**: Simulated stationary colour probes, separately prepared calibration stocks, common path switch, supplied routing and the zero-charge Mamenas–Visser ordered seams. All logarithmic rates are per registered service. An equilibrium inter-charge potential and its strength in GeV/fm remain open. [Official criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L126) · [Design and choices](DESIGN.md)

## Check the return before assigning it an energy

A positive spectral representation of a fixed source requires $W_0W_2-W_1^2\geq0$. Auxiliary states, mixed preparations and common per-visit normalization preserve the inequality. The time-ordered source violates it in both stations at every previously registered stop beyond one hop. At the diameter of one cell, three hops, the two simultaneous 99% intervals are [−0.07804, −0.07472] and [−0.07830, −0.07497]. At 64 hops they are [−0.07685, −0.07351] and [−0.07717, −0.07384]. These observations reject applying a static positive-transfer formula to these three consecutive native returns. [126 measured yes/complement frequencies](ORIGINAL.json) · [Every distance and interval](INFERENCE.json) · [Finite implication](PROOF.md)

## Change the remote preparation, keep both local calibrations

A shared coherent path switch compares the actual turns of two stationary qutrits with bypassing both. One of sixty ordered native seams, including its exact inverse in the same menu, is chosen at both ends each visit. The two observers measure three local SWAP signs on fresh calibration stocks before applying their own booked turns. The public setting uses one AA, one BB and one AB sign per offer, as in the original contour. Both endpoint flags have probability $8/27$ in every tested background. Posting the exact mean contrast of identical tracial standards would leave the ordinary turn idle. Supplying entangled tracial stock pairs between the labs makes the local comparison signs match exactly. Independent stocks leave the two flags independent. Neither stock source has a local polarization signal. The one-end calibration gives exactly the same mean amplitude, 0.92825965, in each background. [Physical sign comparison and full six-level inverse checks](measure.py)

| Fresh background at the two ends | Both-active probability | Effective ground decay per visit | Lab 221117, from separate sign and clock readings | Lab 221151 |
| --- | ---: | ---: | --- | --- |
| Independent | 64/729 | 0.10643653 | [0.10478, 0.10802] | [0.10477, 0.10801] |
| Fair mixture of whole background preparations | 140/729 | 0.05180284 | [0.05095, 0.05260] | [0.05092, 0.05256] |
| Shared entangled stock pairs | 8/27 | 0 | [0, 0.000105] | [0, 0.000105] |

The finite three-mode transfer determines every trace, cyclic, coherent and axial-pair return. Both stations tested all four preparations at six waits and five graph separations. The held trace return after one visit at 64 hops was consistent with 0.89903211 for independent stocks and unity for shared pairs. A common change of basis at each measurement station leaves the predicted returns unchanged when the supplied cartridges and sources are transformed together. [Complete calibration and held banks](RECORDS.json)

For any static preparation, arbitrary remote sign correlation and fixed one-end rate in this repeated fresh-stock experiment, the effective ground decay is bounded by **0.15487842 per visit** at every separation. The two separately measured calibrations put the upper bound below 0.15686 at simultaneous 99% coverage. Even a source orthogonal to the ground gives an effective decay below 0.20328575 on the exact instrument, with measured upper bounds below 0.20610. The fixed tracial comparison standards are native preparations. For a payload with nontracial marginals they remain separately commissioned standards throughout the experiment. Temporally persistent medium states, locally anisotropic cartridges or a probe-dependent comparison bank require their own tests. [Proof, hypotheses and positive spectrum](PROOF.md) · [Uncertainty propagation](headline.py)

## Introduce a clock on the route

Repeat an independently calibrated native turn on the first payload once per serviced path slot during every holding visit. This specified bulk schedule produces an exact slope of **0.07444379 per serviced slot per visit**. At fixed endpoints, servicing one, two or three slots for four holding visits changes the trace return from about 0.485 to 0.360 to 0.267. The two one-clock calibrations predict log costs in [0.07351, 0.07536] and [0.07350, 0.07535]. Feeding those extra native operations into the stationary test fails on the unchanged records. Recoverable trail heating, a specified line of clocks, and the energy of two held charges are distinct measurable preparations. The stationary comparison has supplied no energy-bearing Gauss link. [Altered schedule](measure.py) · [Calorimeter and retrace test](../trail_calorimetry/README.md) · [Native Gauss-link comparison](../gauss_link/README.md)

The HAD and QCD lanes fit a static slope to Wilson-action gauge ensembles. HAD reports $a^2\sigma=0.1667$ at one supplied lattice spacing and identifies the imported 440 MeV convention. QCD similarly measures a slope from plaquette-weighted fields. Those field weights are additional premises for applying the published lattice fit on Mamenas–Visser. The finite divergence theorem admits a flux solution for every zero-total source and admits cycle additions. Its equations require a physical energy assignment to yield static work. The endpoint theorem similarly assumes an experimentally matched energy on the admissible fields. A persistent source-coupled field and a measured ground-energy and length calibration that survives both route controls would address this remaining clause. [Examined sources and provenance](SOURCES.json) · [Finite Gauss problem](../../../../../../Lean/Screen/DiscreteGauss.lean) · [Endpoint-work hypotheses](../../../../../../Lean/Screen/EndpointGroundWork.lean)

## Replay

Run from the repository root. The first command verifies the selection of the old observations. The second generates the new comparison and both simulated stations from the six-level law. The third checks the mathematical consequences of those counts using the standard library. The independent reducer and native producer both accept `--mutate` and exit 1 when the filled route is substituted for the stationary one.

~~~sh
python3 -B model/candidate_laws/mamenas_visser/openwave/row_22/static_force_audit/extract.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_22.static_force_audit.measure
python3 -B model/candidate_laws/mamenas_visser/openwave/row_22/static_force_audit/headline.py
~~~
