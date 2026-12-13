# Does the phase comparison recognize a different breakup?

**Both earlier compactness scores give a false positive after a measured split on each of the six original basis launches.** One revised comparison separates the compact preparations in mean from both tested families of separated preparations, including mixtures between families. It is calibrated on these examples. A difference in means supplies neither a conserved energy threshold nor a verdict on an individual event.

[Joint probabilities](split_phase.json) · [Calculation](split_phase.py) · [Integer checks and new weights](test_split_phase.py) · [Original scores](phase_witness.md) · [Separation and recollision](rank_gap.md)

A [single pure launch can even reproduce its own two means after the split](same_input.md). If no record distinguishes which kind of separation was prepared, the [joint test](joint_score.md) must include interference between them.

## One flag followed by a phase comparison

Use the same twelve holders from 1557806156 to 1557806862, Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies the path and priorities for these simulated follow-ups. Keep the two vacancies and companion mobile, zero exterior, parked faces and matched continuing records including waits. Each sweep takes four counts. Each incompatible comparison uses a fresh launch.

At count 20 ask the [higher electric cost question](rank_gap.md#two-local-determinants-then-one-more-chance-to-meet). Require two neutral groups, an actual vacancy in the electric gap, both three-colour determinant tests and squared cut sum above 12. Keep only the binary answer. The 9,324 passing arrangements, including their electric writes, remain coherent. The six initial columns give a **six-dimensional** space of passing amplitudes X. The pass rate is above .01913 for every normalized input at the stated accuracy. This is a comparison on that image, with no bound for an arbitrary input on all 9,324 arrangements.

On a yes, use the [calibrated bypass](../row_15/phase_price.md) against j additional sweeps of free evolution, with z = 1 or −i on the moving arm. Include all original attempts. The two rates measured on input t with unit norm are

    flag = t† B t,                         B = X†X,
    flag and plus = ½ t† (B + Re(z X†UʲX)) t.

Here Re indicates the Hermitian part. Use the six basis inputs and the equal sums and quarter-turn sums of each pair. Twice the joint rate minus the flag rate recovers the unnormalized signed mean. Divide by the flag rate when comparing selected ensembles. The bypass and comparison are supplied. No observer chooses which separated pattern was present or monitors its later motion.

## Keep the earlier settings

The following conditional means use the two fixed sets of [weights](phase_witness.json) that separate the six compact inputs from the sixteen original minimum-price splits.

| Initial column | Eight-sweep score after flag | Twenty-sweep score after flag |
|---|---:|---:|
| N A | .003769 | .003514 |
| N B | .005544 | .005246 |
| N C | .003569 | .003896 |
| P A | .005427 | .004413 |
| P B | .004552 | .003736 |
| P C | .005437 | .004304 |
| Guaranteed compact lower bound | .0034415 | .0034626 |
| Original split upper bound | .0034286 | .0015388 |

All six pass the old midpoint test as compact. This statement covers the six columns separately. Their arbitrary superpositions need not give that answer. The two-sweep N versus P score also puts all six columns above its old N lower bound after selection.

Even retaining both means cannot resolve the ambiguity. The unselected compact P C point (.00393961,.00396385) lies inside the triangle of the three selected N points with barycentric weights about (.358,.151,.491). These are weights **among successes**. Divide by the respective flag rates and normalize for a mixture before selection. The [rational check](test_split_phase.py) places the point more than .00015 from each side. If each coordinate changes by ε, the compact point and every point in the triangle move by at most √2 ε each. The support inequalities still hold for 4ε < .00015.

This overlap can be realized with pure inputs. Among density matrices on the selected N span with those two means and unit trace, decrease rank along a Hermitian perturbation preserving the three constraints. A rank r support has r² real parameters. Whenever r ≥ 2 there is a nonzero direction, and a positive matrix on the support reaches its boundary in finite distance because the perturbation has trace zero. Iterate to rank one. Every vector in this span is a possible selected output of some coherent N input.

## A revised comparison

Keep the delays 1 through 20 and the same two reference phases. Choose the integer weights `EXTENDED` in [the test](test_split_phase.py) in increasing delay order, real then imaginary. Select the setting in proportion to absolute weight and reverse the signed outcome for a negative weight. The numerical search added constraints along extreme eigenvectors of each of the three families and maximized the gap to a shared threshold. Only the checks of the resulting fixed weights enter the conclusion. This is a new design after inspecting the failed transfer.

| Ensemble | Certified mean |
|---|---:|
| Six compact launches | > .0019048 |
| Sixteen central minimum-price splits | < .0014959 |
| Passing subspace at count 20 | < .0015000 |

The two upper bounds apply to every coherent input within its family and to classical mixing of the two families with the larger bound. A coherent sum across the two requires cross terms absent from this calculation. The comparison commutes with U, so the expected score persists after any additional whole sweeps with no other observation.

Use the earlier 10⁻⁷ error per reference port and 10⁻⁹ per new joint or flag probability, including calibration and rounding. For any one of the six inputs the conditional error is at most 4 × 10⁻⁹ / (.019 − 10⁻⁹), below .00000022. For the revised test let H be the new signed numerator on the passing columns. The 36 settings give each mean of .00150 B − H to within 3.0015 × 10⁻⁹. A diagonal entry costs one such error, and the real and imaginary parts of each off-diagonal entry cost two apiece. The maximum absolute row sum is less than 16 times the single error. Integer leading minors check .00150 B − H > 8 × 10⁻⁸ I before that allowance. The original compact and central split bounds use the [earlier matrix check](phase_witness.md). These are required accuracies for the simulated probabilities.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.split_phase" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_split_phase"
~~~
