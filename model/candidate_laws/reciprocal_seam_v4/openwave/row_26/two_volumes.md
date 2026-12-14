# Can two independent volumes account for the discrepancy?

**Even two volume adjustments fail if both use only the endpoint replacement records and observer 481's colour returns through count four.** The next return removes this information deficit. No proper volumes are measured here.

[Calculation](two_volumes.py) · [Bounds](two_volumes.json) · [Independent controls](test_two_volumes.py) · [One-coordinate comparison](volume_direction.md)

## 2a · Two changes invisible to the same records

Use the [Level 4 path](shared_relays.md) 291–290–481–483–480 of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Start from the same supplied [stationary reference](history_entropy.md) on the ten lines. Use the same aligned visits and fresh trials for each measurement, with every outcome retained. All differences are directions at the reference.

* Y is plus less minus in the [matched contact test](nested_stress.md).
* J is a direction near the [maximum entropy control](boundary_signals.md) less the reference. Use the exact version below so rounding the optimizer cannot create extra information.

Both changes preserve the entire undisturbed reduction to either four consecutive holders at every count. This includes the inner triple, its modular reading M and all records made after a replacement discarding either end without access to correlated prior data. Call these the blind records. A measurement sequence can distinguish the changes even when confined to one holder.

| Reading | J | Y | J divided by Y, allowing errors |
|---|---:|---:|---:|
| W, whole modular difference in nats | .0071398757 | .0005221798 | 13.47 to 13.88 |
| R₄, 481 colour return | −.0013613417 | −.0001312500 | 10.20 to 10.56 |
| S₁₈, signed 291 to 480 contrast | .0038297570 | .0002472630 | 15.22 to 15.77 |

For W use 481's [nine delayed returns](history_entropy.md) with 10⁻⁷ absolute error per frequency. For the distinct volume tests allow 10⁻⁶ on R₄ and on each raw [signed hit](../row_27/signed_cost.md). The respective difference budgets are .00000710, .00000201 and .00000401 including numerical and rounding allowances at fixed calibration. These are resolution requirements on prepared comparisons. Access to the nine delays for W does not grant a volume rule the use of those delays automatically.

### Exact rank and choice of J

Use the [integer Gram matrix](boundary_signals.md#rank-and-the-missing-entropy) of the four reductions on the eleven stationary trace probes. Its rank is eight including normalization. Adjoin the [integer columns](single_history.py) for 481's return at counts 0 through n, before dividing column j by 4ʲ. The exact ranks for n from zero through five are **8,8,8,8,9,10**. Thus through count three all those returns are blind. Count four gives only one of the two missing directions. Count five with all the earlier records determines both. This statement concerns the specified two-time colour trials, each with just one initial measurement and one reread. It does not bound an observer using different interventions.

In the kernel of the reductions fix J by R₄(J) = −.00136134174 and R₅(J) = −.00147740787, selected near the numerical optimizer. The two final rank increases guarantee existence and uniqueness as a direction in the ten-dimensional space. The code solves the constraints over rationals. The resulting trial matches the optimizer within 10⁻⁸ in matrix norm numerically. Only arbitrarily small variations along J are needed. The reference has positive weights, so signed tangent combinations are possible in this preparation family.

## 2b · What a volume interpretation would have to predict

Let m and n be independent inner and outer proper-volume derivatives. Allow different differentiable rules on the stated records. Assume all jointly volume-preserving directions in this plane are physically admitted and that the exact leading [G2 comparison](nested_stress.md#2b--test-the-leading-regional-normalization) applies there. Then W−kM must vanish wherever m=n=0 for the same reference radius ratio to the fourth power k. In linear algebra this says W−kM lies in the span of m,n. **On J,Y the inner term vanishes exactly.** Hence W must lie in that span independently of either radius or action unit.

1. If the inner volume uses just the blind records, m=0 on this plane. The outer volume must respond to Y and satisfy **n(J)/n(Y) = W(J)/W(Y)**. This applies equally with the roles interchanged.
2. If both volumes can additionally use R₄, both restricted derivatives are multiples of R₄. They vanish together on J−[R₄(J)/R₄(Y)]Y. The whole response on that direction exceeds **.00150 nats** at the table scale. The same test allowing S₁₈ alone instead leaves a response below **−.00069 nats**. The bounds use all error corners. They concern the true derivatives, with the indicated ratios chosen to cancel the true extra reading.
3. **Allow both extra readings.** Their ratios differ, so they span the missing plane. Numerically W ≈ −1.412 R₄ + 1.363 S₁₈ there. Both terms are necessary in this basis. This is an information control. Calling those contrasts proper volumes would require an independent geometric calibration.

Consequently mere locality of a reader never establishes blindness. Neither this test nor the one-coordinate comparison covers general volume surveys, restrictions on the accessible tangents, or unbounded corrections to the leading regional formula.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_two_volumes"
~~~
