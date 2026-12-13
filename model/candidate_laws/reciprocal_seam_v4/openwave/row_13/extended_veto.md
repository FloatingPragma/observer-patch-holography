# Can an overlooked neutral gap explain the recovered signal?

**At 4, 8, …, 48 continuing counts a fixed receiver can return the launch and count on 100 per million original simulated trials while suppressing all 64 specified split directions at every earlier age.** These include every fourth-matching minimum with alternating colour on both charged groups and a gap between the groups' charged cores in this sector. Higher-price fragments can still pass. The result is about recoverable information on the complete ten reports.

[Calculation](extended_veto.py) · [Predictions](extended_veto.json) · [Bounds](test_extended_veto.py) · [Original test](veto.md) · [Count the alternatives](floor_space.md) · [Electric ambiguity](electric_twin.md)

## Three questions on the same release

Use the [signed ten](escape.md#one-launch-and-one-release) on the twelve Level 202 holders from 1557806156 to 1557806862. The path and priorities are from release `20261203-electric-seams-v1`, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The observed archive supplies no trials of the new preparation. Use fresh simulated copies, fixed exterior and parked faces. The holder clocks count matched continuing records including waits. At each complete sweep use the same two terminal banks of compact triples as in the [six-input comparison](veto.md). The receiver gets no clock or input label.

On additional challenge copies require two colour determinants, total squared electric reading 12 and an even answer on the fourth matching. Require the same test at intermediate counts regardless of the currently active matching. In path order the charged reports split into two neutral groups of four. Ask what lies strictly between the last charged report of the first and the first charged report of the second.

| Challenge family | Last count | Columns including ages | Removed rank N, P | Least retained squared singular value N, P |
|---|---:|---:|---:|---:|
| Both vacancies inside, 36 directions | 64 | 1,764 | 1,422 and 1,437 | .00093013 and .00115494 |
| At least one vacancy inside, 60 directions | 48 | 2,220 | 1,720 and 1,773 | .00062996 and .00054564 |
| Any nonempty neutral gap, 64 directions | 48 | 2,368 | 1,840 and 1,907 | .00051299 and .00035336 |

The four extra directions in the last row can report uppers where another preparation has vacancies. Electric records alone cannot tell those preparations apart. The gaps in this row span two, three or four neutral positions. This is a test of the space at the fourth price minimum, not a count of all possible gaps at every price. The receiver itself uses occupancy and coherent colour and charge comparisons, including their writes.

## The recovery and the control

Calibrate a separate receiver for each row. Form the [challenge columns](veto.md#a-detector-specified-before-looking-at-the-launches) and append the free columns of the other launch class at each tested stop. In each bank let P remove the span of this combined list, and let F stack the free columns of the corresponding launch class. Put Z = PF. The last column of the table gives the least eigenvalues of Z†Z. The amplitude map on the terminal bank is

    .01 (Z†Z)⁻¹ Z† P.

It sends the matching columns to orthogonal count and input slots with amplitude .01 and annihilates the rejected list for exact projections. All calculated operator norms are below .54. A failure output completes the measurement. The common rate .0001 was selected below the computed minima. It is an achievable setting in this calculation, with no optimization or extrapolation of the tested horizons. Recording each of the three individual charges uses a [different instrument](triple_charge.md).

Numerically the discarded singular values are below 10⁻¹², the included ones above .00014 at cutoff 10⁻⁹. For each bank the total squared errors in the desired amplitudes, the rejected class and the challenged splits sum to less than 10⁻²². Every bank passes more than 1.7 per million on the first lexical central determinant split with squared sum 14 at the last count. A different physical separation can pass.

The [ordinary port test](veto_ports.md) gives a validation independent of numerical rank. At the nominal pass and Bell probabilities .0001 and zero split probability, even allowing 10⁻⁹ absolute error per port and split rate, more than **69 per million** original attempts survive the corresponding monitor and return the desired answer. Use 2,368 separately prepared challenges for the widest test. The first-hit bound applies because every challenge direction is even at link 5 and has the same electric price there. The fourth visit preserves their span, and the signed launch lies outside it. This is a sufficient error budget for a supplied coherent apparatus. No achieved counting precision is assumed. No conclusion about an unobserved trajectory, quark identity or separation work follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.extended_veto" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_extended_veto" "$p.test_electric_twin" "$p.test_floor_space" "$p.test_veto_ports"
~~~

The first command reruns propagation and all six fits. Omit `--mounted` to use the deposited priorities. The smaller tests check the receipts, the independent classification by charged addresses, the timing reduction and the calibration bounds.
