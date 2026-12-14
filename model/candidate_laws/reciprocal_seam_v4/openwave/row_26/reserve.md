# How close must the reference be to the entropy ceiling?

**The five-holder comparison admits a direct test of a proposed area calibration.** A reference whose unused capacity is small enough for the earlier mass bound needs more information than any detector that begins by replacing one end. The signed phase and local parity experiments have sufficient information to run the test. They do not supply the independent area law.

[Calculation](reserve.py) · [Numerical bounds](reserve.json) · [Independent identities](test_reserve.py) · [One-boundary mass argument](outer_ceiling.md)

## 2a · Compare the available records

Use the same prepared Level 4 path 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Hold the exterior fixed. Let p be the reference weights in the [ten-line calibration](branch_bounds.md) and d their multiplicities. For any line mixture q the specified whole entropy is H(q) = −Σ qᵢ log(qᵢ/dᵢ).

Ask for the **largest possible increase in H with the listed records unchanged**. Grant the complete stationary family and exact detector calibration. Under each condition the measured quantities are affine in the initial probabilities. Write them as qR. Match the reference pR. The receipt supplies one maximizing rival for each row.

| Comparison kept fixed | Possible entropy gain in nats |
|---|---:|
| Total mean active price per count | .06177572 |
| Both mean contact rates separately | .06138451 |
| All subsequent records after a sender replacement | .00321295 |
| [Nine signed endpoint comparisons](boundary_signals.md) | 0 |

For the first two rows use the [active frequencies](live_source.md) at 290 and 483. For the third the eight-dimensional record span includes normalization. The last comparison identifies the mixture uniquely. The [local two-visit reader](cost_history.md) also identifies it. These are alternatives on the same input. The act of reading can affect later records.

## 2b · A quantitative condition for the finite implication

For the geometric interpretation only, suppose these mixtures refer to one proper volume, these are the relevant bulk outcomes and a calibrated area law assigns **η times the area**. If the area depends only on a listed comparison then each rival shares the reference area. Any common upper bound on H + ηA must sit above the reference by at least the corresponding gain. If the rival is allowed to exceed the ceiling, charge that excess to the same budget. Where a physical volume condition excludes mixtures, apply the argument only to admitted rivals.

There is a converse for **affine** area laws, and a sufficient test for more general ones. Suppose a measured or derived area change in entropy units satisfies

    η(A(q)−A(p)) ≤ (q−p)·a + e

over the domain, with one calibrated vector a and maximum discrepancy e. Form zᵢ ∝ dᵢ exp(aᵢ), normalized. Subtract the definitions to obtain

    H(q)−H(p) + (q−p)·a = D(p || z) − D(q || z).

Thus the entire surplus above the reference is at most D(p || z) + e. If the area is affine, e = 0 and z is admitted, the bound is attained. With a = R c, minimizing the bound over possible c amounts to matching zR = pR, by differentiation of the log partition sum. This proves the table by supplying both a witness and an upper bound. The first three entries use a numerical solve with a direct entropy cross-check. An area response from a separate geometric instrument could be tested by this identity. Equality for a price designed using the reference alone earns no physical claim.

**The required precision.** The weak trial at .000001 frequency resolution gives at least .00519234 nats. To force a loss in area units above .00459 nats requires less than .00060234 nats of combined slack and correspondence error. Even a perfect reader of every replacement launch fails that particular allowance if the corresponding rival has the same volume. This does not exclude a weaker area loss.

Write Kᵢ = −log(pᵢ/dᵢ). If a separate area response has a = −gK plus an arbitrary constant, the calculated interval for D(p || z) < .00060234 is approximately .89253 < g < 1.11361, with no other errors. The endpoints are roots of a strictly convex log partition difference with minimum at g = 1. A different sufficient condition is a range below .06941 nats across the entries of a + K. Indeed D(p || z) is the log moment of that centred residual. The second derivative of the log moment along the unit interpolation is the tilted variance, at most the squared range divided by four by comparison with the midpoint. Integration with zero initial value and slope gives one eighth of the squared range. Subtract the other allowances before using either test.

These tolerances apply to the family envelope. A physical entropy bound imposed elsewhere may have additional unused capacity. The [rim-clock comparison](chord_survey.md) addresses an independent test of area and equal proper volume. Both that calibration and the [common stress](nested_stress.md) remain open. There is no identification of the screen's total information capacity with the entropy of this prepared register.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.reserve"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_reserve"
~~~
