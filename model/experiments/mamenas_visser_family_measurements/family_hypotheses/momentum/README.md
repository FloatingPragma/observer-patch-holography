# Eight equal energy lines and the measurements that distinguish them

A two-tick energy instrument on the Mamenas–Visser translating guide gives **exactly the same response at eight different windings**. The observers can identify all eight by comparing the signs of three one-site translations. A separate internal polarimeter can distinguish the eight two-triplet colour templates on a calibrated source. Reading both instruments on the same launch reveals whether a spatial label actually predicts an internal one. [Frozen comparison](PROTOCOL.md) · [Complete detector counts](results.json)

## Finite implication

For one chart axis the routed shift is `S(q) = cos(q) I − i sin(q) α`. On an even chart a shift by half the reciprocal period adds π to q, so `S(q + π) = −S(q)`. Shifting a subset of axes multiplies the complete one-tick transfer matrix by the parity sign of that subset. The sign commutes with every repair and every routed factor. After two accepted ticks it squares to one, even if those ticks have different coins or opposite routing order. Every two-tick measurement of the internal transfer at a fixed winding therefore has the same distribution across these eight preparations when its idle reference shares that winding. A receiver that also measures the spatial phase has access to another observable. Without a coherent host, a global sign is invisible on odd ticks as well. The three one-site translation interferometers directly determine which spatial preparation arrived. The result applies to each orbit of eight windings and makes no assumption about additional accidental frequency degeneracies. [Checked finite identities](WindingReadout.lean) · [Translating field](../../../mamenas_visser/defect_field.py)

The material inputs are level-13 cell 0, ports 1, 2, 4, 10 and the zero-service control 7, replayed from the recorded bookings at full contrast. The two stations reach their first two accepted ticks at opportunities (4, 8) and (2, 3) on independent published clock histories. The side-16 Cartesian guide, stationary phase reference, polarized preparations and local analyzer axes are specified apparatus. These are detector simulations using an archived sphere source. The Fourier calculation agrees with direct spatial propagation to within 8.0 × 10⁻¹⁵ in vector norm. [Source extraction](../../nucleons/sphere.py) · [Material and clock record](../../rest_mass/results.json)

## What the two stations recorded

| Measurement | Station A | Station B |
| --- | ---: | ---: |
| Three translation signs recovered, including the held oblique winding | 80 / 80 | 80 / 80 |
| Odd-tick comparisons with idle host recovered total winding parity | 80 / 80 | 80 / 80 |
| Largest difference between an even-tick amplitude and its origin | 0.01181 | 0.01329 |
| Lowest simultaneous bound on a locked internal-template match | 0.99271 | 0.99182 |
| Combined interval across eight matches on the independently prepared source | 0.11582–0.13271 | 0.11671–0.13311 |

Each field quadrature has 131,072 launches and simultaneous signed-mean radius 0.01442. The two-tick matrix residual is below 7 × 10⁻¹⁶. The parked guide and the zero-service port separate the winding effect from a nonzero material rest energy. An odd-tick phase relative to the host splits the eight choices into two groups of four. One-site translations resolve the members within each group.

Both joint source mixtures have uniform spatial and internal marginals. For each station and lot, 8,388,608 launches measure three translation signs and one pair of local polarimeter outcomes on the same preparation. Conditional internal fidelities use all 16 joint basis settings. On the locked lot all eight internal templates follow their corresponding spatial signs. On the independent lot each matching fidelity is compatible with one eighth. On the locked lot with the translation reference dephased, the match intervals span 0.11618–0.13458 across stations. The independent and dephased lots have exactly the same measured joint distribution. The intervals are simultaneous at 99% within the declared family of polarimeter readings. [Two-triplet analyzer and dual frame](../../../mamenas_visser_defect_catalogue/particle_search/colour_and_nucleons.py)

An eightfold line alone carries no identification as the eight gluon components. A supported assignment requires an internal colour response at fixed measured momentum on the same native propagating source. The joint experiment supplies an independently prepared two-triplet system and compares a deliberately locked preparation. It establishes how observers can test that association, while the microscopic origin of the association is a separate premise.

Run from the RER root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.family_hypotheses.momentum --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/family_hypotheses/momentum
(cd Lean && lake env lean ../model/experiments/mamenas_visser_family_measurements/family_hypotheses/momentum/WindingReadout.lean)
```

