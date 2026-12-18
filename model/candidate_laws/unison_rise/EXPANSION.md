# A test of the clock curve without reading its generator

**2a and 2b.** The question here is whether three recorded instruments and the subsequent private signs admit one clock calibration with a de Sitter interpretation. The [reader](receive.py) first delivers the complete settled records to homes 0 and 15. It checks each link of the active version chain, agreement on the consent flag, shared copies of the probe positions, both receiver seals and the common active digest. The following calculation uses the decoded fields and laboratory columns. No initial scalar values or intended energy enter the fit.

[Protocol](PLAN.md) · [Measurements](comparison.json) · [Estimator](comparison.py) · [Expansion test](expansion.py) · [Clock and chord checks](sky.json)

## Three ways to obtain a unit

Measure duration in free-spin radians divided by μ=5. Denote the mean rate in an angular bin of width δ by a and its reciprocal by g. This page uses g in the divided units. On each complete service make 256 fresh trials in each of four settings at each home.

1. Free transition from +X. Read X and Y on separate trials. Estimate a by atan2(Y,X)/(μδ). The service bound keeps each true phase in (0,π).
2. Biased transition from +Z with transverse strength F=4. From the separate X and Z samples estimate a by F X/(1−Z). The [rotation identity](ROLL.md#two-readings-of-one-gap) uses a held mean generator. It requires a nonzero response.
3. Use successive reported positions of the [massive and comparison probes](PROBE.md). Infer a² near the launch from a local difference equation. Predict the entire motion of the massive probe away from the launch using either spin estimate and the supplied spatial stencil. No later held positions are fed back.

A common drive, homogeneous preparation, spatial discretization, μ, F and spin-readout axes are supplied. The estimates have different sources of error. On rise there are 327,680 trials per setting per bin after pooling. Over 37 bins the squared discrepancies from the wave scale in estimated spin standard errors sum to 45.96 and 40.86. The relative RMS errors in the two full spin predictions at the 626 held corners are 0.000472 and 0.001691. Increasing just the actual bias by 12.5% while retaining the old decoder gives a bias discrepancy sum of 14,300 and a propagation error of 0.0896. Each standard error uses linear propagation of independent binomial errors at the observed means. The scores are descriptive. They omit target quantization and calibration uncertainty. See also the [sign forecast](PHASE.md) and the [two-station comparison](BALL.md).

## Exact conversion of a measured bin

In the candidate de Sitter description the instantaneous reciprocal scale is

    r(u) = A cos u + B sin u = b cos(u−c),     b² = A²+B².

Use the first bin centre as u=0. Let h=δ/2 and I=δ/g be the recorded duration of a bin. Integrating 1/r gives a difference of asinh(tan(u−c±h)) divided by b. Taking the hyperbolic tangent of half this difference gives

    tanh(b I/2) = b sin h / r(u),
    f(b,g,h) = b sin h / tanh(bh/g) = r(u).

Thus reciprocal mean frequency and midpoint gain are different. Fit only the two endpoint bins. Form a matrix S whose endpoint rows are (cos u, sin u). Solve for b as the norm of S⁻¹ applied to the two f values. In the code this norm is called L. The geometric radius in the clock units used here is **1/b**. From the resulting A,B predict the **averaged** g at each held site by inverting f. The diagnostic also compares measured and predicted midpoint values under this hypothesis.

For x=bh/g>0, 0 < coth x − x csch² x < 1 follows from sinh(2x)>2x and 1−exp(−2x)<2x. Thus |∂f/∂b|≤sin h. Also 0<∂f/∂g=(sin h/h)(x/sinh x)²≤1. The fixed-point map has Lipschitz constant λ=√2 sin h ‖S⁻¹‖, below one in every comparison, with ‖S⁻¹‖=(1−|cos span|)⁻¹ᐟ². This proves uniqueness in the tested positive branch. Endpoint errors e bound the change in (A,B) by ‖e‖ ‖S⁻¹‖/(1−λ). The measured midpoint discrepancy additionally pays the local g error and sin h times this coefficient error. The code allows 10⁻⁷ for integration and arithmetic on g, on top of [the wave rounding bound](PROBE.md). The field and clock waveforms are numerical, with a separate [interval calculation](NUMERIC.md) for integration.

For a measured [optical increment](OPTICAL.md) d rather than nominal δ, keep the spatial stencil fixed and convert a²+1/4 by (δ/d)², including its rounding allowance. For half-bin uncertainty use f=g sinc(h) x coth x, |sinc′(h)|≤h/3, and x coth x≤1+x. This bounds |∂f/∂h| by b+h(g+bh)/3. Moving the angular basis costs at most b times the angle error. Apply the same contraction bound using the worst inverse norm and λ over the calibration interval. The two different launched tapes together have at least 99% optical coverage under the supplied Gaussian pin model. Quiet has no such launch. Repeated uses of a single tape are dependent.

## What the held intervals say

The last two columns use a second, less restrictive comparison. In the homogeneous model r″+r=6Er² and r′²+r²=K+4Er³. Estimate the central r, slope and E by integrating this equation and matching only the first, middle and last duration bins. **Leave K free** and report its inferred value. This numerical shooting fit has no general uniqueness guarantee. The original normalization predicts K=1. In clock units the signed term scales as inverse volume under the three-dimensional interpretation. No matter source has been identified.

| Preparation | Active bins | Largest fractional error of endpoint prediction | Incompatible interior bins at nominal δ | Three-bin E | K |
| --- | ---: | ---: | ---: | ---: | ---: |
| quiet, vacuum, horizon | 37 | 0.00288% | 0 of 35 | +0.000003 | 0.99995 |
| turn | 23 | 0.00159% | 0 of 21 | +0.000008 | 0.99997 |
| rise, early, late, detuned | 37 | 0.333% | 35 high | −0.000552 | 1.00004 |
| positive | 37 | 34.31% | 35 low | +0.047305 | 0.99996 |
| outward | 20 | 1.34% | 18 low | +0.015624 | 1.00000 |
| negative | 37 | 19.42% | 35 high | −0.035155 | 0.99998 |
| equilibrium | 37 | 123.59% | 35 low | +0.096218 | 1.00014 |
| frozen | 37 | 123.59% | 35 low | +0.166665 | 0.33334 |

The measured optical interval still excludes the pure curve on 25 bins of rise and six of late. It leaves the zero-energy cases compatible. The frozen control fits the unrestricted equation with a wrong K. The quadratic interpolation through three bins on quiet gives RMS 0.01536 on the remaining 34, against 0.00000721 for the two-bin sine law. The same mask gives 0.01787 against 0.00224 for rise. The [matched preparation](SELECTION.md) independently tests the sign and the zero condition.

## Which modular comparison survived?

For the fitted r=b sin η shift the optical origin using the fitted phase. On the edges of each bin form x=log tan(η/2). The model predicts Δx=b I. The [quiet line theorem](../unison/round_screen/INTERVAL.md) gives modular increments Δx/(2π) for its conformal interval algebra. With the supplied private reference the corresponding hand parameter is μ I/log 3. These parameters have a constant conversion on the zero-energy interval. A classical catalogue of commuting records alone supplies neither flow. The line theorem is a limiting field theorem. The finite laboratory tests a prediction for actual clock and sign statistics.

On quiet, two endpoint wave readings yield b=0.99999887 with allowance 0.00000187 at nominal δ. The inferred 37 modular increments range from 0.009788 to 0.039067. The predicted elapsed time is 3.285278. The free and biased reads give 3.285308 ± 0.001832 and 3.289700 ± 0.004166, with one propagated counting standard error. The independent 3,949 private signs after gaps of two or more prefer the endpoint-predicted curve by 249.86 nats even against a separately optimized stationary sign probability for each gap and axis. The frozen control reverses that comparison. The working interval was selected by a preparation. There is no stationary positive rate on waiting, saturation and delivery versions of this program.
