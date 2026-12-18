# How long is a report on the field's clock?

[Registration](PLAN.md) · [D's experiment and reader](spectrum.py) · [Counts](spectrum.json) · [Independent checks](test_spectrum.py) · [Running charge clock](DURATION.md)

**3a · A scale from two records.** D times a wait. AC and XZ
read a population ratio and a phase. On the central comparison
the two banks separately give **14.23 and 14.25** units of D's
statistical time for a complete report, if the field and source
share one thermal time. The reader takes no temperature or report
duration as input. The exact conversion on this hypothesis is
π²/log 2. The count intervals are much wider than the difference
between these estimates.

**3b · What decides it.** The waiting law has a positive thermal
two-point completion with a unique inverse temperature in D's
units. The same completion fixes a relative frequency for each
pair of source levels in equilibrium with that field. The
[running charge clock](DURATION.md) **fails** the resulting
frequency test if it times the two exposures and D's fair service
with one conversion. The waiting experiment alone does not put
the source in equilibrium or prove that a physical instrument
keeps this time.

## Two stopping rules on one apparatus

Use D, B, A, C, X, Z, U and T at the [registered Level 202 opening](PLAN.md).
These are fresh controlled simulations. Write cᵢⱼ for D's
randomized return probability on two independently chosen words.
For the [six mixtures](contacts.py), write

    sᵢ² = 8cᵢᵢ,     b = sᵢsⱼ,      cosh d = 8cᵢⱼ/b.

The setting vectors uᵢ obey 8cᵢⱼ = 1−uᵢ·uⱼ. Define a service
separation by t = −log q where q is the probability of no record
ticks. Use independent services and ranks. A quarter service retains
each tick of one fair service with probability one quarter. Its
quiet probability is 2^(−1/4) by Poisson thinning. This is a
statistical time coordinate on the comparison.

A local question at i asks for a self return. Take two steps of
a separate fair walk per miss. Succeed if the walk has never
returned to zero before the self return. After n misses the
probability of this event is C(2n,n)/4ⁿ by reflection of the
paths after their first return, or by counting paths strictly on
one side of zero. Summing over the geometric number of misses
gives √cᵢᵢ. Use independent copies for i and j.

Launch only on a quiet service. Otherwise record zero cost.
On every launched comparison choose one of the following.

* With probability 1/2 require a cross return and a quiet service.
* With probability 1/4 require the two local successes.
* With probability 1/4 require those successes and two quiet services.

The first successful comparison ends the wait, including either
local branch. The one-step success chance h and mean cost M,
in sixteenths of an attempt averaged over *all* opportunities, are

    h = [2q cᵢⱼ + (1+q²) √(cᵢᵢcⱼⱼ)] / 4,
    M(t) = q/(16h) = 1/[b(cosh d + cosh t)].

This follows by summing the geometric series. The [signed
comparison](../returnpair/SCALAR.md) instead counts a local success
against a cross success. In the normalization here it gives
1/[b(cosh d − cosh t)] for |t|<d by the same drift argument.
The coefficients are part of the apparatus. D's actual positive
wait uses no imaginary time or coordinates. Its symmetry in the
two service orientations defines M at negative t. Suppressing
the last branch changes the readings.

## What thermal extension is possible?

Suppose a stationary two-point function has the signed spacelike
reading on an open interval for a separated pair. Require a
thermal strip of width B>0 in D's units. Specifically the ordered
function must be analytic for −B < Im z < 0, continuous up to the
spacelike intervals, and its lower boundary must give the reversed
ordering there. The two orderings agree at spacelike separation.

**Necessity.** Subtract the analytic function

    W(z) = 1/[b(cosh d − cosh z)]

near the real interval. The difference has zero real boundary
values there, so Schwarz reflection and the identity theorem give
equality on the strip away from the poles. The lower boundary
therefore requires cosh(t−iB) = cosh t throughout the interval.
Hence B is a positive multiple of 2π. Any multiple larger than
2π puts poles at ±d−2πi in the interior. This fixes B = 2π.
At the midpoint W(t−iπ) = M(t). Thus the positive waiting cost
tests a second restriction of that same function.

**Existence at the level of two-point functions.** With Fourier
weight exp(i f t), the full transform of the midpoint is

    M̂ᵢⱼ(f) = 2π sin(fd) / [b sinh d sinh(π f)].

Use continuous limits at f = 0 and d = 0. For d>0 close the
integral over a rectangle of height 2πi. The top contributes
−exp(−2π f) times the bottom, the sides vanish and the enclosed
poles are ±d+iπ. Their residues give the formula. Thus each
pair's spectrum divided by its own zero mode is

    χᵢⱼ(f) = [π f / sinh(π f)] [sin(fd)/(fd)].

Positivity requires the full matrix. On the unit sphere let
Lᵢ(n) = (1−uᵢ·n)/sᵢ. The uniform angular inner products of
Lᵢ^(−1+if) and Lⱼ^(−1+if) are sin(fd)/(f sinh d). Indeed,
represent the settings by the unit timelike vectors (1,uᵢ)/sᵢ
and the directions by (1,n). Under a common boost that gives the
null vector time component w, L changes to L/w and solid angle
to dΩ/w². The latter follows by differentiating the aberration
formula (x−v)/(1−vx) for the cosine x along the boost. The
integral is invariant. In the rest frame of i integrate
(cosh d−x sinh d)^(−1+if) over −1≤x≤1 with density 1/2.
This proves the inner product formula and positivity after the
positive factors 1/sᵢ and the common frequency weight.

Taking the upper boundary multiplies the transform by exp(π f),
the lower by exp(−π f). This follows by shifting the integration
line within the strip and taking distributional limits. Both have
at most linear growth. They are positive matrix measures, and one
is the frequency reversal of the other with the required thermal
ratio. This gives a two-point completion on the comparison chart.
It assumes access to the exact family of waiting laws and uses
the continuous coincident limit for the self response. Finite
samples alone cannot prove strip analyticity.

**A normalization control.** The matrix of χ alone has an eigenvalue
below −0.00002 at f = 0.1 for these six settings. Retain the
factor d/sinh d when normalizing by the two self spectra. The
[angular integration](test_spectrum.py) checks this distinction.
Even the correct spectrum can have negative off-diagonal entries.

## A clock comparison with no temperature in the decoder

Let a,b₀ be the probabilities of a single active answer and blank
on one side of the [delivered source](../../clockmatch/README.md).
The two active labels have equal weight in the preparation.
Put g = log(b₀/a)>0. A transition and its reverse each have
midpoint weight √(ab₀). The average over modular fractions
0≤u≤1 of aᵘ b₀^(1−u) is (b₀−a)/g. Their ratio is

    R(g) = g/[2 sinh(g/2)].

If the same stationary thermal time acts on both instruments,
the positive source angular frequency f in D units satisfies
g = B f. This follows by applying the thermal boundary relation
to the forward and backward matrix units of the transition. In
particular, the two weights must have ratio exp(−B f). For this
field that statement is equivalent to χ₀₀(f) = R(g), since
x/sinh x is strictly decreasing for positive x. This equivalence
provides a way of measuring the implied frequency. It cannot
establish equilibrium by fitting a single transition.

The reader uses the [sealed counts](../../clockmatch/receipt.json)
at the centre. It forms g from the two active counts combined
and the blank count. On the coherent copies the pair occupation
differences with and without a final quarter turn give the imaginary
and real parts of each fringe. Take the loss of argument between
the open and completed fringe as θ, on the branch checked by the
[exposure generator](../../scatter/ECHO.md). The implied time per
report is θ/f. Separate copies read the two banks. The inversion
uses only the central spectrum, g and θ.

| Bank | Gap estimate | Frequency interval | Report duration interval | Estimate |
|---|---:|---:|---:|---:|
| AC | 0.69344 | [0.10779, 0.11294] | [13.628, 14.858] | 14.228 |
| XZ | 0.69314 | [0.10774, 0.11289] | [13.645, 14.877] | 14.247 |

The source's exact weights give g = log 2, and the complete pair
of banks gives θ = π/2. With the unique strip this implies a
duration π²/log 2. The spectrum also gives the following withheld
cross checks. At f = 2 the normalized cross response between the
first two displaced axes is in [−0.00155, −0.00149], while the
oblique and Y comparison gives [0.01369, 0.01373]. Both agree
with the angular calculation. At f = 1 the central response is
in [0.27201, 0.27205]. Omitting the last branch gives 0.31970
on the same finite grid.

**A decisive mismatch on these endpoints.** The charge clock's
upper bound of 1.414 for two exposures would require f>1 on both
banks, even at the lower phase bounds. Then χ₀₀(f) is below 0.28,
whereas R(g) exceeds 0.97. Including the earlier delivery and
using either of the two specified retry conventions also gives
intervals disjoint from both banks. A rate for the intervening
charge phase, a mean duration for fair service and thermal time
for the reports cannot all be identified as proposed. Neither
the charge gap nor the active-to-blank frequency is a rest mass.
A physical comparison needs an independently timed report on the
same events or a demonstrated coupling to a thermometer.

## Finite comparisons

The [receipt](spectrum.json) gives quiet counts, the central hit
count, its control and the other four hit counts in registered
order. A literal check at five quarter services gives 13,834
launches in 32,768 opportunities and 218,689 paid comparisons.
The grouped samples estimate h and q directly from the independent
trial law. Keep every failure in both denominators. For each of
903 rates use √(32/(2N)) + 10⁻¹¹ at N = 2⁴⁸, covering input
rounding. The central source adds four population rates and
sixteen individual seat rates with N = 2²². The joint exception
under these sampling laws is at most 1,846 exp(−32). This does
not include the separate [charge clock errors](DURATION.md).

Each real or imaginary fringe difference has error at most twice
the rate bound. A disc of radius r about the observed complex
value z gives angle error arcsin(r/|z|). Bound both endpoint
angles, then divide by the opposite frequency limits. For M use
ordinary ratio bounds. The trapezoid sum uses both orientations,
spacing hₜ = log(2)/4 and |m| ≤ 128. For the complete response
b ≥ 0.36. The omitted samples contribute at most

    4 hₜ exp(−128 hₜ) / [b(exp(hₜ)−1)] < 3 × 10⁻⁹.

By Poisson summation the infinite grid adds shifted transforms at
f + 2πk/hₜ for nonzero integers k. For |f|≤2 their combined
absolute size is below 10⁻³⁹ using 2π|x|/[b sinh(π|x|)]
at each shifted frequency x. Allow 10⁻⁸ in total for tails,
aliasing and arithmetic. Use the omitted-branch control only
as a finite grid statistic. Sum all sample bounds with absolute
weights, then bound the normalization at zero frequency. These
bounds hold across the band even when the frequency is chosen
from the data. The reader retains the proved sides of the root
bracket using the monotonicity of the exact central transform.
