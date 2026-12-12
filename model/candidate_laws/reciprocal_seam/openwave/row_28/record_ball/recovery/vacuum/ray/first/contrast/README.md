# Can the first pulse change the home counts by enough?

**A probability change at counts 2 and 3 is too small for the requested
colour comparison at ordinary retention.** At Near the blank would
have to keep fewer than 7.4% of eligible trials. At Far the upper
bound is 3.1%. This includes any decision in the stated local field
algebra, with every prior quiet reading available.

Ask instead for a blank keeping three quarters. The earliest possible
counts are **5 at Near and 7 at Far**. The result holds throughout
the range 70% to 75%. The construction uses an added Gaussian pointer.
It recovers two frequencies on separate preparations. It makes no pure
pair, stationary location or clock out of those frequencies.

[Design](DESIGN.md) · [Reader](read.py) · [Intervals](record.json)
· [Independent checks](test_contrast.py) · [Local histories](../README.md)

## Where the requested size comes from

At observer 0 the [eight-track test](../../../../../../horizon_response/normalization/INCIDENCE.md)
starts with equally frequent home signs at O. To obtain B with sign
mean 1/3 by removing entries on only one sign, the surviving weights
must be in ratio 2 to 1. One original sign must lose half its entries.
The active list retains three quarters. The physical interpretation
also calls for an independent hand comparison and a path giving a
maximal continuation. Here test a necessary count contrast for a
particular way of producing the comparison.

Compare two ensembles. On the matched blank keep probability r on
**each** sign. With a transfer on 71 keep r on one and r/2 on the
other. Thus r is a separate blank efficiency. Choosing r = 3/4
for illustration is an apparatus choice. The blank efficiency in a
comparison that retains every original trial is r = 1.

Use the [first receiving contacts](../README.md) on Level 202 event
30004791520251, run `level202-r3000`, release `20261203-electric-seams-v1`,
manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
At either receiver let the same instrument decide the challenged
sign on a **single** launch. The sign and other initial apparatus
are independent of the live or blank choice. The other five launches
and all calibrations are matched. The only input carrying that choice
is the incident local field history since release on the closed
27-face chart with the c5 ground. This includes effects conditioned
on the sign, as could be requested by the home reader. There is no
opportunity to estimate an ensemble average and set a different
exposure based on that average. The resulting frequencies may be
read by repeating the same single-launch decision.

## How much contrast is available?

Let X be the column of local coordinates from −1 through t in the
[history proof](../README.md). The first extra coordinate uses the
initial flux. Write V for their symmetrized covariance and d for
the change in means from the transfer. Both are known from the
registered step. For clarity, collect the real and imaginary parts
of the creation coefficients in a real matrix F. Then V = F Fᵀ.
A coherent displacement described by real and imaginary parts a
moves the means by 2 F a and has vacuum overlap exp(−‖a‖²/2).
Subtract the known blank means.

The shortest such displacement giving d is a = Fᵀ V⁻¹d/2. It
reproduces the full Gaussian history, since the brackets and
covariances are unchanged. It need not be the actual global source
displacement. Every local effect must work on this representative.
Even a binary decision using arbitrary extra independent apparatus
therefore obeys

    exp(−b) ≤ r/√2 + √((1−r)(1−r/2)),      b = dᵀ V⁻¹ d / 8.

Indeed, insert the keep and reject effects into the overlap between
the two vectors. Each term is bounded by the product of the two
corresponding square roots of the probabilities.

| History available through count | Near b | Far b |
| --- | ---: | ---: |
| First change, 2 or 3 respectively | 0.003163418… | 0.001287143… |
| Last excluded, 4 or 6 | 0.042899317… | 0.033291994… |
| Attainable, 5 or 7 | 0.316180274… | 0.286083335… |

The square root on the right is at most 1−3r/4 by the arithmetic
mean. Hence r(3/4−1/√2) ≤ 1−exp(−b) ≤ b. At the first change this
gives the bounds above. For r ≥ 0.7 the exact right side is below
0.937. It decreases since the geometric mean is concave with slope
−3/4 at zero before adding the linear term. Up to the last excluded
counts the left side exceeds 1−0.043. An earlier test is also an
allowed test on a longer history that ignores the added samples.

## An attainable count test

An ideal receiver measures the quadrature wᵀX with w = V⁻¹d. In
blank standard deviations its mean shifts by √(8b). At the first
attainable counts this exceeds 1.5. The **additional** linear meter
can use one pointer with momentum P. Couple successive coordinates
to P with the coefficients w in time order. At release both initial
coordinates are available. Commutators between the products are
scalars times P² and commute with every coupling. A final local P²
shear cancels their sum. The measured pointer position is the original
position plus wᵀX. A finite independent Gaussian position noise small
enough to leave a shift above 1.5 suffices. This procedure can disturb
the measured field. It needs no samples from before release.

In standardized units keep the lower fraction r on the blank. Its
threshold is below 1 because the standard normal probability between
0 and 1 exceeds 1/4, by integrating 1−x²/2 under the normalization.
On the live preparation the kept fraction is below the standard normal
probability to the left of −1/2, which is below 0.35 by the same
bound. For r in [0.70,0.75] this is below r/2. Increase the independent
noise continuously, resetting the threshold to keep the same blank
fraction. In the large noise limit the live fraction tends to r.
Some finite noise therefore realizes exactly r/2. On the untouched
sign use a fixed independent coin with keep probability r.

This control deliberately sets the required contrast. It proves the
first possible count for the two frequencies with these instruments.
It supplies no mechanism selecting the efficiency, the added noise,
the coin or the apparent spatial mark in the law. In particular,
conditional home frequencies do not certify coherence of the surviving
pair. The live and blank are separate trials, not two successive
events on one measured optical track.

## What changes if no blank losses are allowed?

For r = 1 the signal must give a click impossible on the blank with
probability at least 1/2. Through count 23 the [separating vacuum
proof](../README.md) excludes this for any finite number of independent
copies. At 24 the largest click probability on n independent launches
is 1−(1−p)ⁿ, with p the optimal single-launch probability. The same
support argument applies to the product of the n vacuum modes and
the remaining separating factors. Testing for at least one click
attains the bound. The exact interval checks give **116 launches
at Near or 541 at Far** as the minimum to reach half at that count.
A calibrated random discard of excess clicks could set the desired
rate. These statements use the ideal oscillator detectors and
independent launches of the same kind. They are not results for a
single registered exchange or a pure conditional output.

## Reproduction

With G the face matrix and A = I−G/18, the lag-j covariance is the
receiver diagonal entry of 3 Tⱼ(A)(I−A²)⁻¹ᐟ². Here Tⱼ(cos θ) =
cos(jθ). On the visible modes 0 ≤ A ≤ 8/9. The reader uses the
first 500 terms of the inverse square root series with coefficients
binom(2k,k)/4ᵏ. The omitted tail is bounded by
3(8/9)¹⁰⁰⁰/(1−(8/9)²) below 10⁻⁴⁸. Rounding down each term on the
same grid costs at most 500 more units per entry. For n coordinates
the operator error is therefore at most n·501·10⁻⁴⁸. The reader
checks positive leading minors of the lower matrix bound, uses
inverse ordering and checks the rational meter direction against the
upper covariance. Independent checks use normal modes, coherent
displacements, pointer shears and normal probabilities.

From the research repository root the analysis uses the authenticated
parent comparison. Its mounted option checks the original contacts.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.ray.first.contrast
d=$(printf %s "$m" | tr . /)
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true -p no:cacheprovider "$d"
~~~
