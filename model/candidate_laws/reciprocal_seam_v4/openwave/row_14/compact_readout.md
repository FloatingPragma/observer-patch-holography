# Which charge readings survive the compact octet selection?

**A fixed score on two electric cuts distinguishes the initial N and P classes in the mean.** The same score works at every complete sweep from count 48 through 76, both with and without a monitor for a previous split. The mean charge between those cuts loses this property on the selected reports.

[Scores and probe means](compact_readout.json) · [Calculation](compact_readout.py) · [Integer checks](test_compact_readout.py) · [Free and monitored releases](../row_13/intact.md)

## What the holders record

Use the [signed ten](../row_13/escape.md#one-launch-and-one-release) on twelve holders from 1557806156 to 1557806862. Release `20261203-electric-seams-v1`, Level 202, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the path and priorities. These are simulated follow-ups. Keep the compensator mobile, faces parked and exterior fixed. N and P refer to the neutral and positive **initial nine** respectively. The complete ten has the same composition in both classes.

Use fresh launches at each stop. Count the holders' matched continuing records including waits, four per sweep. In the free trial make no intermediate measurement. In the monitored trial stop on the first completed count with adjacent vacancies separating two neutral charged groups, as in the [first-split test](../row_13/intact.md#longer-waits-with-failures-included).

At the terminal count require the [octet comparison](../row_13/octet.md) on the two teams of three positive reports. All six must fit in nine consecutive positions and the third and fourth must be adjacent. A stopped or failed attempt scores zero. On a pass read the signed cuts after sites 2 and 8, from 1557806147 to 1557806144 and from 1557806848 to 1557806851 respectively. Write L and R for those readings in thirds. The two-cut score uses only the integer L² + R². It does not consult the stop, monitor setting, minority position or remaining pattern.

| L² + R² | 1 | 2 | 4 | 5 | 8 | 9 | 10 | 13 | 18 | 25 | 26 | 29 | 36 | 37 | 40 | 45 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 500 × score | −500 | −500 | −500 | −229 | 140 | 500 | 343 | 73 | −149 | −500 | −500 | 500 | −500 | −500 | 283 | 95 |

The table is an exploratory calibration. The fit selects bounded weights to increase the worst signed mean across both schedules, the eight stops and both classes, using a smooth minimum over the eigenvalues of the signed three-column forms. The displayed integers fix the detector for verification. The score is dimensionless. It uses the two local contributions to the electric term without assigning them a conserved energy.

## What this distinguishes

On the rounded banks the mean is **below −.00057 for N and above .00059 for P**, counting every launch. This covers every superposition and mixture of the three minority positions within each class. A common mixture of ages is unnecessary. It also works with ordinary colour names alone in place of the octet analyser. Require exactly two of the three left names to agree. On the signed colour span the probability for this event is [three quarters of the octet probability](../row_13/octet.md#where-the-three-bits-come-from) on every charge pattern. The mean is multiplied by that same factor.

For a control keep both cuts but use (R − L)/3 on passes. At free count 76 the mean on P with minority A lies **between** two N means, even when dividing by pass frequency.

| Launch | Mean per attempt | Mean on passes |
|---|---:|---:|
| N, minority A | .117368 | .689842 |
| P, minority A | .118219 | .691803 |
| N, (A − B)/√2 | .119591 | .701332 |

No threshold on either charge mean separates those inputs. The [unselected charge comparison](class_charge.md) uses a different sample.

Counts 44 and 80 were excluded from the weight fit, though other readings had been studied at these ages. The zero threshold still works at 44. At 80 the monitored N input proportional to (8, −4, 1+i) scores above .0001. A retrospective threshold of .0003 on the octet mean separates all ten ages on both schedules, with N below .00011 and P above .00054. This is a fitted ensemble test. It establishes neither an identifying mark on a single attempt nor the uninterrupted identity, mass or binding of a nine.

## Verification

The [36 probe means](class_charge.md#how-to-check-every-amplitude) use units of 10⁻¹⁰. Restrict each reconstructed form to the three columns of its class. Integer leading minors certify the inequalities for that bank. Errors ≤ ε on each directly recorded mean perturb either block by at most (1 + 4√2) ε. At ε = .00005 the original eight signs remain resolved. The sensitivity assumes the calibrated score and includes no certified propagation enclosure or claim about available shot counts.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$p.compact_readout" --mounted
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_compact_readout"
~~~

Omit `--mounted` for the deposited wiring.
