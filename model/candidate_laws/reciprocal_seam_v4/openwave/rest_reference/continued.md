# After the collision, leave all three signals moving

**At every complete stop over 40 further sweeps the probability of a compact pair and a separated third report exceeds 99.2% for both tested speeds.** An initially split target has probability below 21.6% throughout that interval. The comparison starts from a single [terminal measurement](outgoing.md) on separate copies at count 390. Capturing the probe, reading the gap in flight and identifying individual constituents are all unnecessary.

[Bounds at every stop and direct checks](continued.json) · [Calculation](continued.py) · [Independent layer test](test_continued.py) · [Row 04](../row_04/README.md)

## What the holders can check

Repeat the [Level 4 guide experiment](passage.md#the-observers-and-their-clocks), release `20261203-electric-seams-v1`. The archived contacts and priorities, manifest digest, prepared width, reference, clock alignment and detector are unchanged. The launches are simulated follow-ups. After 390 + 5k continuing counts per holder, including waits, read the ordered positions x < y < z. Score one if y−x ≤ 4 and z−y ≥ 10, zero otherwise. Use every launch. Each stop uses fresh copies with no earlier position measurement.

| Launch | Bound at each k from 0 to 40 | Direct rate at 40 | Bound at each k from 0 to 60 | Direct rate at 78 |
|---|---:|---:|---:|---:|
| Compact, d = .58 | ≥ .99728 | .998432 | ≥ .99583 | .968271 |
| Compact, d = .86 | ≥ .99232 | .998426 | ≥ .98486 | .949332 |
| Split, d = .58 | ≤ .21591 | .002115 | ≤ 1 | .004064 |

These are inequalities for the individual terminal frequencies at the ideal calculated inputs. They do not give a joint probability of staying together at every instant. No detector marks the three positions before the selected stop. The late control matters. As appreciable probe amplitude returns toward the pair, the estimate from one stop weakens sharply. At k = 78 the lower bound for d = .86 is only .12323 even though the direct check is above .94.

## Why the inference works

Use the [four calibrated reference settings](outgoing.md#how-to-use-ordinary-position-reports) at k = 0 to form the matrix m(x,y;z). Let J discard positions outside x < y < z. Choose any pair amplitude A and single amplitude h. The calculation takes a leading singular component of m, with its magnitude included in A. Compute δ = ‖m − J(A ⊗ h)‖ on the ordered positions. It is .004945 and .010468 or less for the compact launches and .063857 or less for the split. Singular vectors here compress the comparison. Any other choice works at the cost of its own measured error.

In each alternating layer propagate A and h independently by the registered pair and single exchanges. To compare with the true three-report update H write F for that product update. The difference HJ − JF vanishes wherever the second and third reports use different active pairs. Their order is then fixed. When both use link (j,j+1), the only ordered output on that link is y = j, z = j+1. The joint exchange fixes that occupancy. The independent propagation gives a contribution from all four assignments on the link, even the three that J would initially discard. The left report undergoes the same unitary on either calculation. Removing it preserves the norm. With a = (1−i)/2 and b = (1+i)/2, sum the squared moduli of

    A(x,j) h(j+1) − [a A(x,j) + b A(x,j+1)] [a h(j+1) + b h(j)]

over active left endpoints j and x < j. Take the square root to get the layer error. This also covers adjacent first and second reports since j already belongs to the active link on its right. The [test](test_continued.py) checks the formula against explicit three-report layers with arbitrary complex inputs, including reversed or coincident free assignments.

Each subsequent true layer preserves norm. Hence after 2k layers the discrepancy from the restricted free product is at most e = δ plus the sum of the layer errors. Let c be the squared norm of that restricted product and r its squared norm on successful positions. The true probability p obeys both

    |√p − √r| ≤ e,       |√(1−p) − √(c−r)| ≤ e.

The two bounds together give the table. The direct checks at k = 0, 40, 78 use all registered three-report visits, independently of this product approximation. The finite decimals are numerical evaluations with rounding margins, without a rigorous floating point enclosure.

An error η in the recovered initial vector increases e by η **once** for every stop. No stability assumption on the chosen singular vector is required. With total variation at most ε per setting, exact weights and a common phase convention, η ≤ 2√(2D) ε by the four-setting inversion and the zero sum of each probability error vector. For example ε = 10⁻⁶ gives η below .00325. This is a sensitivity calculation for a supplied apparatus.

For the [signed ten](../row_13/intact.md) the interaction and alternatives differ. To use this argument there, identify a smaller independently propagated comparison for the entire measured launch family and bound its error at every contact, including all cuts where the fragments change order. A fixed final receiver can otherwise [create an apparent rest phase](../row_15/phase_filter.md) by choice of calibration.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
LDC_ROOT=../large-defect-collider .venv/bin/python -B -W error -m "$m.continued" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_continued"
~~~

Omit `--mounted` and `LDC_ROOT` for the deposited chart and exchange.
