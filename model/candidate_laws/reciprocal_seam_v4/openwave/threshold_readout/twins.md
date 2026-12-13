# Identical charge reports, different first responses

**Two stationary preparations give every pair of lower positions probability 1/15 at every unperturbed stop. A one-count pulse at holder 14 makes holder 53 distinguish them.** The first resolved line moves from .014675 to .016769 radians per sweep. The contact coefficient, paths, clock, impulse and detector are unchanged. Independent charge measurements at 14 and short trials at 53 predict the switch.

[Recorded probabilities](twins.json) · [Calculation](twins.py) · [Independent checks](test_twins.py) · [Two moving charges](dressing.md) · [OW-23](../row_23/README.md)

## What the holders compare

Use the [same six-holder guide](dressing.md#a-source-and-a-receiver-on-the-same-guide), Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The enrolled path is 14 → 32 → 35 → 34 → 73 → 53. Each holder counts continuing records, including waits. One sweep has three counts, visiting cuts (3), (2,4), (1,5). Two lowers move among four colours. Two held colours balance the charge. Keep the same exterior and all reciprocal writes. The archive supplies contacts and priorities. Stationary mode preparation, the test pulse and the matched clocks are supplied for these simulated follow-ups.

On independent copies at each stop ask whether each end holds a lower. Write P for yes at 14 and R for yes at 53. During **only the first count** supply an integer circulation q on cut 1 returning via 32 → 70 → 29 → 17 → 14. Undo the circulation before the second count. The pulse changes no link at 53. Only cut 3 exchanges during the pulse. On cut 1 the electric reading E = 4(1−P) stays fixed throughout that count. Consequently the difference in electric price χ(2qE+q²), with χ = 1/108, gives exactly the input phase exp(iβP) up to a common phase, β = 8χq. The return path is held fixed within each trial and contributes only a scalar.

For sweep U and a stationary mixture with weights p, compare at n completed sweeps

    Dₙ(q) = Pr(R | −q) − Pr(R | +q)
          = 4 sin β Im ⟨U⁻ⁿ R Uⁿ P⟩.

Expand exp(iβP) = I + (exp(iβ)−1)P. The term quadratic in the second summand cancels between signs. A disconnected product of means is real and contributes zero. A complete charge record made immediately before the pulse also gives zero because the phase then acts separately on each recorded word. The calculation uses integer fields and the registered count generators throughout.

## Why unperturbed charges leave information out

Choose an orthonormal basis diagonalizing U and reflection of the path. Each matching commutes with reflection, including the electric square since reversal negates the reversed fluxes. A mixture diagonal in this basis repeats its charge histograms every sweep. Only the three distinct stops in a sweep need checking.

The following dimension bound uses just the allowed moves and reflection.

* The 15 two-lower words have nine reflection orbits. This gives at most nine independent entries before normalization at the start.
* Changes in probabilities within a layer conserve the sum within each connected block of permitted exchanges. Hence the changes lie in the span of the differences of word indicators joined by one permitted swap, averaged with their reflections.
* [Rational elimination](test_twins.py) gives dimensions 2, 4 and 4 for these three spaces. Together they span eight dimensions. Since the three changes sum to zero, compatible triples of changes have dimension 2 + 4 + 4 − 8 = 2.

Thus the entire unpulsed record of single-stop joint charge distributions has rank at most 11 on the 15 mode populations. At least four independent population changes leave it fixed, including normalization. Small changes about the uniform mixture retain positivity. This exact result says nothing about making several measurements on one copy, which can change later outcomes.

For the two numerical examples, sort sweep phases from 0 to 2π in the convention Uvⱼ = exp(−iθⱼ)vⱼ and start indices at zero. Stack the 45 word probabilities of each mode in a column. Project the desired mode-population difference onto the null space of this matrix with one extra constraint equating the other pair's weights. Scale that vector x to maximum absolute entry one and take p = (1 + .98x)/15. The numerical null-space cutoff is 10⁻¹⁰ relative to the largest singular value. The maximum discrepancy from 1/15 is below 10⁻¹³ including the two intermediate stops. The exact dimension argument does not assume that these particular rounded weights match exactly.

## Two independent calibrations before the held pulse

1. **Local lines.** For each pair (a,b) prepare (vₐ + z vᵦ)/√2 for z = 1, −1, i, −i. On separate copies read P at n = 0 and 1 without a pulse. Half the difference of the first two probabilities, plus i times half the difference of the fourth and third, gives Zₙ = ⟨vₐ|P|vᵦ⟩ exp(−iωn). Thus −arg(Z₁/Z₀) measures ω and |Z₀|² gives the strength at 14. Mode selection uses the computed spectrum. The independent local probabilities determine the numbers used below.
2. **Populations.** Calibrate one column of Dₙ(7) per pure mode at n = 3 through 16. Add a row of ones. The resulting square matrix has smallest singular value .00459476. The same 14 contrasts on an unknown stationary mixture and its normalization recover all 15 weights. Fourteen independent linear readings are minimal for arbitrary populations on these 15 modes. This inverse uses no result from the held pulse q = 21.

| Pair | Local ω | Local strength | Weight difference in A | Weight difference in B |
|---|---:|---:|---:|---:|
| 5, 6 | .014674712 | .013667222 | .05521737 | 0 |
| 1, 2 | .016768990 | .071398732 | 0 | .10571023 |

Both pairs have opposite reflection signs. R is the reflection of P, so the contribution of each pair to Dₙ(q) is 4 sin β (pₐ−pᵦ) |Z₀|² sin(nω). Equal populations cancel the line even when the local transition is strong. The other 103 circular pair distances exceed .116 radians on the nominal guide. This isolation and the two reflection signs come from the checked calibrated model.

## Held result at holder 53

On fresh copies now use q = 21 and N = 8192. At the two independently measured frequencies Ω report

    Y(Ω) = (4/N²) Σ_{n=1}^{N−1} (N−n) Dₙ(21) sin(nΩ).

A sine at frequency ω contributes its amplitude times F(Ω−ω) − F(Ω+ω), where F(x) = [sin(Nx/2)/(N sin(x/2))]², F(0) = 1. The prediction keeps only the two calibrated lines. The independent propagation computes all terminal probabilities. The small responses in the other channel include leakage from the nearby line.

| Mixture | Predicted at first ω | Read at first ω | Predicted at second ω | Read at second ω |
|---|---:|---:|---:|---:|
| A | .003018207 | .003018211 | .000023014 | .000023008 |
| B | .000230166 | .000230168 | .030185882 | .030185830 |
| Uniform | 0 | 0 | 0 | 0 |

**Error budget.** These are simulated probabilities. Suppose the absolute error on each probability is at most ε = 10⁻⁸. Assume the calibrated mode preparations, pulse geometry and frequency isolation above.

* The omitted lines contribute below .0000061. Their arguments in F are at least .099 from a whole turn, so each difference is bounded by 1/(N sin(.099/2))². The sum of absolute sine amplitudes is at most one, since Σₐ pₐ Σᵦ≠ₐ |Pₐᵦ|² = Σₐ pₐ(Pₐₐ−Pₐₐ²) ≤ 1/4.
* Calibration errors perturb the population matrix by at most 2√210 ε in norm, leaving its smallest singular value above .0045. Each row of the residual on true weights has error at most 4ε. Each reconstructed weight difference therefore errs by at most 4√28 ε/.0045 < .000048.
* Each Z has error at most √2 ε and magnitude above .116. Thus the frequency error is below 2.5 × 10⁻⁷ and the squared magnitude error below 10⁻⁸. The sum of the two absolute weighted strengths stays below .01. The derivative of F has magnitude at most N/3 by its triangular Fourier coefficients.

Together these allow .00002773 for line strengths and weights, .00005462 for frequencies at the chosen filter centres, and below .0000001 for terminal probabilities and the [calibrated χ interval](dressing.md). With omitted lines the total is below **.00009**. A threshold of .001 resolves the switch. This budget excludes mode preparation errors. No finite sampling campaign is claimed.

**Scope.** These are two charged transitions within the same prepared inventory. Their weights and gaps account for the scale-sensitive response at fixed coupling. Neither is established as the lightest charged excitation of v4. A response intrinsic to the interaction and its independently predicted onset remain unresolved. Comparing complete unperturbed position records alone cannot settle that question.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.twins"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_twins" "$p.test_dressing"
~~~
