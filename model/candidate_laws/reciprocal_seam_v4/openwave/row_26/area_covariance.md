# Can the ordinary reference predict the required area change?

**One covariance would suffice if the field numbers account for the entire response of the area survey.** This is a testable restriction on the observer interface. One inherited six-owner completion reading falls below 9.7% of the required entropy slope under this restriction. The [quantum comparison](quantum_guard.md) relaxes it. Neither calculation measures a gravitational pull.

[Prediction](area_covariance.json) · [Calculation](area_covariance.py) · [Controls and bounds](test_area_covariance.py) · [Four survey counts](ball_survey.md) · [First implication](SteadyBounds.lean)

## 2a · One preparation throughout

C fixes |T|<R, 0<R<2. D has access to the same calibrated questions and the survey on the same ball in C's frame. Use the [steady pulse](steady_packet.md), with its axis tag inaccessible. Vary **t=A² from zero**, always averaging over six signed electric axes. Changing the probability of a fixed pulse would define a different experiment. The energy density slope is 1/2. The conformal answer is s=4π²R⁴/15, by the [three electric strips](angular_strip.md) and [thermal limit](strip_limit.md). The pulse twice as wide has the same local slope throughout this interval despite eight times the total energy. A coherent displacement in one *known* direction can have the same energy and unchanged regional entropy. Its mean field varies as √t. The untagged, differentiable preparation matters.

On all three axes use the [192 clock modes and overflow convention](field_entropy.md). For bin I let m=∫ᵢ h², N its reference occupation, q=N/(1+N), M the first overflow number. A selected electric axis has displacement ±R²√(tm) in that bin. The generating function of its displaced thermal number is

    G(z) = exp[t R⁴m(z−1)/(1−N(z−1))] / (1−N(z−1)).

This follows by integrating the coherent Poisson generating function over the complex Gaussian displacement of variance N. Differentiation at zero gives R⁴m ∂G₀/∂N. The axis is common across all bins in a trial. Averaging the three products gives a sum of first derivatives with weight 1/3. Thus the log probability derivative L of the whole capped word is

    L = (R⁴/3) Σ_axes,bins m U,         E₀ L = 0,
    U = (n−N)/[N(1+N)]  for n<M,        U = M/[N(1+N)]  for overflow.

The tail expression is the derivative of log qᴹ. Denote the entropy derivative of this word by sₙ. With the capped weight β_M from the detector and variance I=E₀ L²,

    sₙ/R⁴ = Σ_bins m β_M = 2.62294732…,
    I/R⁸  = Σ_bins m²(1−qᴹ)/[3N(1+N)] = .11024890….

The tail removes the conditional variance of an unresolved geometric excess. The ratio sₙ/s is .99660048 numerically. The analytic loss is less than .0077 by the detector's bin, tail and overflow bounds with the constant profile. These statements concern the effective comparison with ideal operations. The number answers alone do not establish the quantum entropy of a general region.

## 2b · The boundary experiment

In a trial let Y combine the raw four measurements of the [survey](ball_survey.md). Divide each by its own positive reference mean, then take weights (1, −2/3, −1/2, 1/6) in the order shell, interior, local shell, local interior. Use a fixed sampling design. If a local average is a ratio of pooled totals, use the normalized numerator minus normalized denominator instead for that term. The derivative of the expected trial statistic gives the required combination of log slopes.

Let W be the joint capped word. Differentiate the law of total expectation on its fixed support. Write a for the proper area derivative at fixed volume, A₀=4πR², b for the difference in the rim and interior mean marker-density log slopes. Up to survey errors,

    a/A₀ = Cov₀(Y,L) + r − b/2,
    r = Σ_w P₀(w) d/dt Eₜ[Y | W=w] at 0+.

This gives a way to test the area premise at the ordinary reference **without resolving a change in mean attraction**. Establish the joint measurement or a justified equivalent. Prove a fixed conditional survey response or bound r independently. Estimate the covariance on common reference trials. Two independent trials paired by the analyst would erase the covariance. Control b and calibrate ηA₀ independently. For a one-sided test an upper bound on s+ηa suffices. For instance if the covariance estimate has error e, |r|≤u, |b|≤v and the finite survey adds at most w in relative slope, a conservative upper bound is

    sₙ + |s−sₙ| + ηA₀ [estimated covariance + e + u + v/2 + w].

Add any error from actual delivery, changing the clock, centre or region, calibration and finite preparation. For a moving boundary subtract the vacuum of that same geometry on both arms. Its entropy difference vanishes identically along a pure vacuum change. The cancellation requires a common differentiable identification of the algebras and a fixed convention for edge terms. The physical entropy derivative has to agree with this subtraction, or its extra term must be included. A bound below the source margin in [the one-sided implication](SteadyBounds.lean), with controlled area expansion error, would force positive curvature in this frame.

**A control that defeats the shortcut.** For one bin let the extra question be whether the number exceeds M. It commutes with the capped readout. Conditional on overflow the answer has reference probability q, with derivative δN/(1+N)². The covariance misses qᴹ δN/(1+N)². Access to other modes or a changing marker population can likewise matter. A general bound with r=0 is unavailable.

## How much can one actual completion reading carry?

Take the ordinary distribution of the [six-owner experiment](code_stationarity.md), conditional on the two primary births. The release and two Level 202 manifest digests are in [the calculation receipt](area_covariance.json). This is an audit of the **available range** of that reading. No joint preparation of those holders and the Maxwell strip has been registered.

The values d=1,5,25 have weights 2,30,100 out of 132. Thus Z=log d has reference variance (ln 5)²(5/36+10/121)=.57383614… nats². If one such outcome has a fixed, possibly randomized, conditional law given a single W, then

    |δ E Z| = |Cov₀(Z,L)| ≤ √(Var₀ Z · I).

The geometric prediction uses Z in nats, with no fitted multiplier. A fixed offset such as log 4 from the full rim drops out. Numerically the upper bound is about .0959 of sₙ. The test bounds it below .097 without precision quadrature. Indeed 1/[N(1+N)] is convex and h²/[n(x)(1+n(x))]=(8π²/3)x(1+x²). Jensen gives

    I/R⁸ ≤ (8π²/9) Σ_bins m ∫_I x(1+x²) dx < .1115.

The last inequality uses outward intervals. Thus one such completion variable cannot satisfy even the upper stationarity inequality for this source with small errors. With the same number-only input, even summing 106 such readings with **independent reference fluctuations** is insufficient for exact balance. No independence of adjacent physical cuts has been established.

Splitting bins further at fixed coverage decreases I to zero because the sum has a factor bounded by the largest bin mass. The mean entropy derivative stays positive. This rules out any fixed bounded-variance readout using just those increasingly fine number words in the stated limit. It says nothing against a coherent measurement, a survey with additional records, or a boundary with growing fluctuations. In particular a measured failure here identifies a limitation of an instrument. It leaves the v4 law and both gravity rows undecided.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.area_covariance"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_area_covariance"
~~~
