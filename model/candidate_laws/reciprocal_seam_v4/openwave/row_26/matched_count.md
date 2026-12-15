# Can one mode retain the beam response as the bins get finer?

**Yes, if the observer combines amplitudes before counting.** The predicted count slope is 2.005033 in units of R⁴λ². A fixed multiplier 2.625289 reproduces the regional entropy slope 5.263789 in the limit. The mode's own entropy slope is only 4.270894. Independently erasing the relative phases before combining makes the calibrated signal tend to zero.

[Forecasts](matched_count.json) · [Calculation](matched_count.py) · [Checks](test_matched_count.py) · [Beam and controls](null_beam.md) · [Clock modes](current_ball.md#a-finite-word-c-can-count)

## 2a · What C would count

Reuse the [beam experiment](null_beam.md) exactly. Homes 1359201950 and 1359201945 provide the fifth-write calibration in group 4077605815. Separate colour guides supply the signs at E and D 1538…1541, two continuing records per sweep. The receipt pins the beam data and Level 202 manifest. The following detector is **supplied on the limiting scalar field**. The finite sign tapes have no oscillator counts.

On fresh trials C uses the longitudinal gradient of the flat field ψ about the diamond centre, with T=R tanh(s/2) on the central line. Use the difference of right slopes in squared drive t between the two untagged arms, keeping every outcome. Divide by R⁴λ², with λ the flat time derivative of the null profile in C's frame. The two quadratic profiles have exactly opposite longitudinal derivatives. Their powers cancel after any common linear collection. What survives is the linear displacement

    v(x) = H(x) √[(1+x²)/3],     H(x) = 2π√x/sinh(πx),     β(x) = 2πx.

In the [nested bins](strip_limit.py) at level j project onto H in each bin. Write bᵢ=∫ᵢH² and use H²-weighted means. Then vᵢ=√bᵢ ⟨√[(1+x²)/3]⟩ᵢ, nᵢ=⟨1/(exp β−1)⟩ᵢ and βᵢ=log(1+1/nᵢ). Let

    A = Σ βᵢ vᵢ²,      D = Σ βᵢ² vᵢ²,      uᵢ = βᵢ vᵢ/√D,      κ = D/A.

Combine the oscillators coherently with unit vector u, then count quanta k in that single output. The blank marginal is thermal with mean N=Σ |uᵢ|² nᵢ and variance N(1+N). A displacement w changes its mean by |u†w|². The calibrated score κ(k−N) has slope κ|u†v|²=A. Here κ is a detector weight.

**Why this filter?** For any longitudinal displacement w,

    Σ βᵢ |wᵢ|² − κ |u†w|² = min_z Σ βᵢ |wᵢ−z vᵢ|² ≥ 0.

To bound the longitudinal modular cost from below on every displacement and saturate on v, a single positive multiple of a mode count must have this form. The positive difference of the two quadratic forms must kill v, forcing the mode parallel to βv and fixing the multiplier. This is a bound on individual displacements. The signed beam comparison uses the cancellation above. Other profiles can be orthogonal to u with positive cost. The [transverse control](null_beam.md#challenge-the-beam-identification-first) can even keep the whole central reading.

## Limit and failure control

At finite j this is the longitudinal contribution to **unclipped** modular energy. The scalar contribution is still present in the regional comparison. It tends to zero by the [clock calculation](current_ball.md#a-finite-word-c-can-count). Replacing the sums by integrals gives

    A = 8π²/15,       D = 8ζ(3)+40ζ(5)/π²,
    DN = 4[ζ(2)−ζ(3)]+20[ζ(4)−ζ(5)]/π².

Indeed for y=2πx, v² dx=(4/3)y(1+y²/(4π²)) Σₗ₌₁…∞ l exp(−ly) dy. Multiplying by the thermal mean replaces l by l(l−1)/2. Integrate the powers of y. Although v alone has infinite unweighted norm at zero, βv is square integrable even with weight 1+2n. On each bin the ratios of positive β values and of √(1+x²) values are bounded by 1+2⁻ʲ. The bin βᵢ lies between its endpoints. Hence the unnormalized mode functions βᵢH⟨√[(1+x²)/3]⟩ᵢ converge to βv in that weighted norm by domination. The same bounds give convergence of A.

Independently randomizing each bin's sign preserves the blank and every individual bin count. It removes all cross terms. With aᵢ=βᵢvᵢ² the surviving fraction is Σaᵢ²/A²≤max aᵢ/A. Jensen gives βᵢ≤⟨β⟩ᵢ and positive covariance gives aᵢ≤∫ᵢβv². Since sinh(πx)/(πx)≥1+x², the integrand is at most 8π/3. Thus the fraction is at most 8π·2⁻ʲ/(3A).

| j | Coherent score slope | After sign erasure | Scalar remainder | Blank score variance |
|---:|---:|---:|---:|---:|
| 4 | 4.739938 | .079277 | .515166 | .93400 |
| 8 | 5.231057 | .004562 | .032713 | 1.04714 |
| 10 | 5.255607 | .001135 | .008181 | 1.05284 |
| limit | 5.263789 | 0 | 0 | 1.05474 |

At N=.134851 in the limit the mode entropy derivative uses log(1+1/N) instead of κ. The [thermal number law](field_entropy.md) also gives a bounded alternative. Score a nonzero count by κ(1+N)² and subtract its blank mean. The slope is identical at t=0 since click probability has derivative 1/(1+N)² in N. Its blank variance is 1.19698. The actual predicted click slopes for speeds 0,+.6,−.6 are .00002734, .00000685 and .00011299 per t. If comparing two slopes by differences at small positive t, independent samples of M per arm have leading calibrated standard error √(2 Var/M)/t. Finite variance alone gives no guarantee of adequate sensitivity.

## 2b · An independent survey could fail

Suppose a survey Z=η times proper area at fixed proper volume responds only through this count with a fixed conditional law. Assume square-integrable readings and differentiable means under the thermal shift. Its response per unit count shift is Cov(Z,k)/[N(1+N)] at the blank. Stationarity for this beam would require that ratio to be −κ in the limit. Thus Var(Z)≥κ²N(1+N)=1.05474 by Cauchy–Schwarz. Restricting the channel to the click alone gives the stronger minimum κ²N(1+N)²=1.19698. These are sharp for unrestricted real scores. An actual area is constrained separately.

This is a conditional test of independently surveyed covariance. Assigning the negative calibrated score as area would encode the answer. Phase control across bins, identification of the regional field and an independent area and volume measurement remain open. Nothing here equates the chosen mode's entropy to the region's or establishes a physical geometry.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.matched_count"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_matched_count"
~~~
