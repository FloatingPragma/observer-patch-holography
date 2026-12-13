# How much extra price could belong to the charged pair?

**At most 2.44 × 10⁻⁶ radians per continuing count** for an extra term common to the charged preparations under the assumptions below. A price on every lower remains invisible. Both alternatives always have two lowers. This bounds an excess for converting neutral ends to charged ends, with no absolute rest-energy assignment.

[Three comparisons](pair_limit.json) · [Calculation](pair_limit.py) · [Checks](test_pair_limit.py) · [Recorded sign counts](pair.json) · [Apparatus](PAIR.md)

## Three phases from six sign reports

Use the [same compensated ends](PAIR.md#one-experiment-two-neutral-ends) on Level 1, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. On fresh copies compare the supplied neutral modes N, one lower per end, with P, both lowers at the left. Each end includes three held colours, k routed to its outer holder. Count one continuing record per holder from release. All reciprocal writes and rejections enter the [two sign comparisons](PAIR.md#separate-the-field-from-the-local-comparison).

For j intervening links call the charged-minus-neutral phase D(j,k). Use the argument of the first sign mean plus i times the second. Assume a calibrated relative phase and each price difference in (−π/2, π/2). Whole turns would require another calibration. The existing simulated banks give

| Path | j | k | D in radians | Radius below |
|---|---:|---:|---:|---:|
| 7–6–20–78 | 1 | 1 | .0835787164 | .000001520 |
| 0–4–8–11–10–36–74 | 4 | 1 | .3335789638 | .000001520 |
| 0–4–8–11–10–36–74 | 4 | 0 | .3355421153 | .000001522 |

## Cancel the line and bound the residual

Suppose the same line price s applies per intervening link and the end contribution depends on the split but otherwise agrees across paths. Write

    D(j,k) = j s + Hₖ,      Hₖ = R + F(dₖ²).

Here R is an extra price for the two charged ends together, independent of the split. F is the remaining response to the squared detuning of the two end positions, with F(0) = 0. The electric square gives dₖ = (6k−9)χ/2. Thus d₀² = 9d₁². The only shape assumption needed is F(9x) ≤ 9F(x) at x = d₁². Concavity from zero suffices. The registered contact has F(x) = 2(√(g²+x)−g), which obeys the inequality. We allow other shapes and do not fix R to the registered value zero when making the inference.

    U = [32 D(1,1) − 5 D(4,1) − 3 D(4,0)] / 24
      = (9 H₁ − H₀) / 8
      = R + [9 F(x) − F(9x)] / 8  ≥ R.

The coefficients cancel the line exactly. The reader uses no numerical exchange, electric coefficient or previously fitted end price. The source used those coefficients to prepare N. These are reused simulated results.

For the measured order H₀ > H₁, this upper bound is sharp for the shape assumption alone. For any R ≤ U interpolate linearly through (0,0), (x,H₁−R) and (9x,H₀−R). The slopes are nonnegative and nonincreasing. Thus there is **no lower bound** from this assumption alone. If R is additionally a sum of two equal nonnegative contributions with no further offset, either contribution is between zero and 1.22 × 10⁻⁶. That equality is extra input. In fact the individual end changes in the registered apparatus are √(g²+dₖ²)−g ± dₖ, of opposite signs here. Dividing the observed conversion cost equally has no independent justification.

## Error and controls

Use the [simultaneous count allowance](PAIR.md#resolution) from the original experiment, 2⁴⁶ simulated trials per sign setting. For each phase the angular error is at most asin(√2 ε / |observed complex mean|) for sign error ε. Sum the three radii with absolute weights 32/24, 5/24 and 3/24 and add 10⁻¹² for numerical rounding. The resulting 99% sampling interval for **U** is [−2.627, 2.440] × 10⁻⁶ radians per count, conditional on the apparatus and sampling model. Only its upper endpoint bounds R.

For a sensitivity check add ±10⁻⁵ to the first generator on the two configurations with both lowers on one end. This projector commutes with the first matching, annihilates N and fixes P. Every D and hence U shifts by that signed amount. Direct propagation gives disjoint control intervals [7.639, 12.706] and [−12.361, −7.294] × 10⁻⁶. The controls use deterministic probabilities rounded to the count grid and the same error allowance. A positive U alone would allow zero R. A negative upper endpoint would exclude nonnegative R under the model.

Adding 4.75 per lower instead changes none of the six sign distributions. The lower inventory is fixed throughout. The inferred bound cannot constrain that common shift, a free electron mass or the cost of creating a lower from the vacuum. See the [reference test](../consensus/REFERENCE.md).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
.venv/bin/python -B -W error -m "$p.pair_limit"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_limit" "$p.test_pair"
~~~
