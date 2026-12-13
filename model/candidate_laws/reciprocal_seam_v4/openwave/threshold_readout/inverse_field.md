# Which electric interaction remains after allowing for propagation?

**Changing the delay weights changes a ratio of effective interactions by more than 20% on the first four cuts.** Any separate gain, delay or linear memory at each sender and receiver cancels from this comparison. A second experiment uses weak pulses to try to cancel the final signal. The fixed-ratio prediction misses on both preparations. Moving the comparison two cuts along the same guide reverses the effect on the positive preparation. This limits its interpretation as a universal coupling.

[Measurements](inverse_field.json) · [Calculation](inverse_field.py) · [Tests](test_inverse_field.py) · [Earlier single pulses](nine_scale.md) · [Action of the sampled field](cut_action.md)

## Prepare and read all eight cuts

Take the [two stationary launches](../row_15/nine_meter.md), N and P, on the ten holders from 1557806147 through 1557806862, Level 202 radius 7,904. Release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac, supplies the contacts and priorities. These are new simulated follow-ups. Keep the ninth exchange parked, all electric prices including its wait, zero exterior and the original four continuing counts per sweep. At each cut j the adjoining holders apply exp(iθFⱼ), with flux Fⱼ in thirds. On a fresh copy the pair at i later reports Fᵢ. No early readout. The preparations, pulse calibration, calendar and hold are supplied.

Reuse the [eighteen-phase slopes](nine_scale.json) for each individual pulse and the [reciprocal visit indices](reciprocal_clock.md). Combine **both** staggered arrays of four. Call the derivative at index lag n+2 from j to i the entry Bₙ,ᵢⱼ. The two-index shift puts the first local answer at n = 0. Only n ≥ |i−j| of matching parity contribute. All entries through n = 9 are measured in at least one direction. We use reciprocity for the other, checking agreement where both exist. B₀ is positive diagonal. This alignment compares different appointments and makes no assumption of uniform elapsed physical time.

## Invert before comparing strength

Let B(z) = Σ Bₙ zⁿ. With y the eight mean deviations shifted by the two indices and J the applied phases, y = B J to first order. Its inverse V gives the drive J = V y needed to produce a prescribed response. This defines the effective interaction on these eight variables. Repeated propagation through these same variables is removed by inversion. For example,

    V₀ = B₀⁻¹,    Vₙ = −V₀ Σₘ₌₁…ₙ Bₘ Vₙ₋ₘ,
    V₂,ᵢₖ = (B₁,ᵢⱼ B₁,ⱼₖ / B₀,ⱼⱼ − B₂,ᵢₖ) / (B₀,ᵢᵢ B₀,ₖₖ)

for consecutive i,j,k. The second expression subtracts the propagation expected through j. Every one of the six values exceeds .09 on both recorded lines. A field equation coupling only neighbouring cuts with one variable per cut would give zero, even allowing arbitrary self memory. More hidden variables can mediate the residual. In the source calculation each B comes from the ordered cut commutator of the [registered turns](reciprocal_clock.md#two-observers-and-a-waiting-link). Inverting the retarded relation makes no assertion of a unique microscopic Lagrangian.

For four consecutive cuts starting at a, add a to both subscripts in

    Qₐ = V₀₂ V₁₃ / (V₀₃ V₁₂).

Here subscripts denote entries of V(z). The two products have the same source indices and the same receiver indices. Any invertible diagonal filters on the left and right of B cancel, even complex or frequency dependent. Arbitrary terms confined to the diagonal of V also drop out. A common propagation factor per link cancels since 2+2 = 3+1. In particular an off-diagonal kernel Lᵢ(z) Cᵢⱼ Rⱼ(z) z^|i−j| with fixed C gives constant Q, even though B itself can change everywhere. The [test](test_inverse_field.py) exhibits such a control. This argument excludes neither mixing different cuts in the instrument nor a bypass in the readout.

Compare z = 1/5 and i/5. Each **extra sweep** carries the same attenuation 1/25, with phase zero or π respectively. This weights the measured delays in analysis. It does not require changing the interaction, building a periodic drive or identifying an undamped resonance. For either setting x = z² is real. All four entries used in a ratio have a nonzero leading coefficient at the first allowed delay. The corresponding travel powers of z cancel.

| Preparation and cuts | Equal signs, x = +.04 | Alternating signs, x = −.04 |
|---|---:|---:|
| N, 0–3 | 1.98399 to 2.00903 | 2.44280 to 2.47461 |
| P, 0–3 | 2.53881 to 2.59365 | 3.14720 to 3.21668 |
| N, 2–5 | 1.16137 to 1.16625 | 1.22302 to 1.22799 |
| P, 2–5 | .85732 to .87141 | .80715 to .81948 |

Even a separate temporal factor f_d(z) for each distance d, common to the guide with arbitrary fixed Cᵢⱼ, would multiply Q at every placement by f₂²/(f₃ f₁). The relative change at 0–3 exceeds 20%, while at 2–5 it is below 6%. The difference survives the stated errors on each line separately. The comparison was chosen after inspecting the single-pulse records.

## Exact bounds including the unmeasured future

Use the similar matrix Gᵢⱼ = z^(i−j) Bᵢⱼ. The same row and column shifts on its inverse leave Q unchanged. With d = |i−j|,

    Gᵢⱼ = x^max(0,i−j) Σₖ≥₀ B_(d+2k),ᵢⱼ xᵏ.

Take the measured sum through n = 9 as G₀ here. Each measured slope has absolute allowance .000025, covering the [Fourier inversion](positive_action.md#what-a-positive-model-must-predict) at mean error 10⁻⁶ including calibration. Every later slope is bounded by 81/2, since the commutator of two flux operators, each centred to norm at most 9/2, has norm at most twice the product. For m available terms use the entrywise error

    Eᵢⱼ = |x|^max(0,i−j) (.000025 + (81/2)|x|ᵐ)/(1−|x|).

With W = G₀⁻¹ and H = |W| E, the largest row sum of H is below 1/5. Summing the inverse series gives |G⁻¹−W| ≤ (I−H)⁻¹ H |W| entrywise. The calculation uses rational arithmetic, checks every denominator away from zero and rounds the bounds outwards in millionths. These limits assume the same stationary preparations, clock alignment and calibrated flux range for future readings.

## Predict one later reading without observing the intermediate cuts

Use the inverse to request a unit slope on cut 3 alone at output index 2, then zeros. For n = 0 through 4 drive column 3 of Vₙ at the first appointment with local index n on each addressed cut. The [test](test_inverse_field.py) checks the linear prediction at all eight outputs through this prefix. For the last drive at index 5 only cut 0 affects the requested reading. Write aᵢⱼ and bᵢⱼ for the coefficients of V at delays d and d+2. Constancy of Q₀ requires

    b₀₃ = a₀₃ (b₀₂/a₀₂ + b₁₃/a₁₃ − b₁₂/a₁₂).

This control uses only B₀ through B₄. The unconstrained prediction uses B₅ as well. Neither uses the new train observations. Apply the chosen last pulse on cut 0 at count 11. At count 15, local index 7, holders 1557806147 and 1557806144 read their flux. No intermediate result is used to adjust the pulses.

| Launch | Last drive, fixed ratio | Last drive, full inverse | Observed slope, fixed ratio | Observed slope, full inverse |
|---|---:|---:|---:|---:|
| N | +.015052 | −.049646 | +.085562 | within 10⁻⁷ of zero |
| P | +.017346 | −.036982 | +.131007 | within 10⁻⁷ of zero |

The receipt stores drive weights in billionths. Multiply by ±10⁻⁵ on independent launches, with final means for the two signs in trillionths. Divide their difference by 2 × 10⁻⁵. The natively propagated slopes agree with the linear predictions within 10⁻⁷ in numerical replay. For the **specified drives**, the sum of absolute weights is below 6.9. Repeated differentiation bounds the central-difference bias by 4.5 (9 × 6.9)³ × 10⁻¹⁰ / 6 < .000019. Mean error η adds at most 10⁵η. Prediction from the calibrated slopes costs at most 6.9 × .000025. Even η = 10⁻⁷ resolves both misses. The ratio intervals above, not precision of a drive tuned to the recorded estimates, test the whole class of filtered models.

**Scope.** The effective interaction varies with temporal comparison on one specified set of measured variables. Eliminating the other charged degrees of freedom can produce this variation at fixed electric coefficient 1/108. Changing location changes even the direction of the effect. There is no independently predicted onset from the lightest charged excitation or universal dependence on transferred momentum here.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.inverse_field"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_inverse_field"
~~~
