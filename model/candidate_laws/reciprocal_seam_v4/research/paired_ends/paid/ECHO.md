# Which echoes would require a third direction?

**Two pairs independently recover three response
directions.** On a particular interpretation of
those responses, seven observers could exclude
every simply connected constant-curvature optical
plane using ratios of round trips on their own
clocks. The [source](../../../openwave/row_28/ray_clocks.json)
contains no measured echo.

[Reader](echo_rank.py) · [Controls](test_echo_rank.py) ·
[Ray assumptions](../../../openwave/row_28/ray_clocks.md) ·
[Clock and volume ambiguity](CLOCK.md)

## 2a · Reconstruct from the signs alone

Use the [pair experiment](../../../openwave/row_28/pair_chart.md)
on Level 202 group 4077605815, radius 13952, release
`20261203-electric-seams-v1`, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Local indices 0 to 5 refer to 1359201938, 1359201939,
1359201950, 1359203431, 1359201945 and 1359203430.
The [input](../../../openwave/row_28/ray_clocks.json)
has SHA-256
`283ab91fd73f2f1c1fea105621cef747ba2c4bcf3744ba3f91b4e95ea521d41b`.
These are simulated follow-ups. The hidden field
is equally likely 0 or −1 and independent of the
vacancy preparation. Hold the resolved weight at 1/2.

On separate copies each pair asks whether both
homes are neutral and their exchange sign is odd.
Use all launches. Pair 02 stops at 2, 6, 12, 14,
18, 20, 28 and 30 continuing writes. Pair 45
stops at 4, 14, 16, 22, 60, 62, 78 and 90. Form
an eight-entry column from half the rate difference
for the opposite X launches. Do likewise for Y
and Z. Call the three-column matrix A.

The smallest singular values are .02079909 at 02
and .01814560 at 45. An error ε per rate has
operator norm at most √24 ε on A by the sum of
squared entry bounds. At ε = 10⁻⁷ both ranks are
three. An affine model with d coordinates factors
the three contrasts through d dimensions. Hence
two coordinates fail in that class.

Subtract the centre rates and solve for coefficients
on A separately for each pair. The two unused
diagonal launches have coefficients
±(1,1,0)/√2. The shifted centre has (5/9,0,0).
Multiplying the coefficients by the three half
differences at 24 and adding its centre predicts
the rates at write five. For the diagonals they
are .02710550 and .03249425. For the shifted
centre the rate is .02742684. On both pairs every
residual and prediction error is below 10⁻¹²
on the simulated probabilities. This retrospective
test uses the launch labels and sign rates alone.

## 1 · What is two-dimensional here?

At fixed weight m the [history theorem](../../../openwave/row_28/history_cone.md)
gives the positive block (mI+r·σ)/2, |r| ≤ m,
for the factored input. The extreme directions n
lie on a two-sphere. Mixing the opposite extremes
n and −n with probabilities (1±ρ)/2 gives r/m = ρn.
The radius records a contrast. Varying the direction
and contrast fills a three-dimensional ball.
Many different mixtures give the same interior
report. For variable weight, comparison of all
return histories orders changes by Δm ≥ |Δr|.
Correlating field and launch can require two blocks.

These are probabilities and order on preparations.
The weight is not a clock reading. The six labelled
preparations below are not six located stations.
A physical interpretation has to predict readings
on independently identified events.

## 2b · A test on seven clocks

Hypothesize that C and six stationary observers
called ±X, ±Y and ±Z can be matched to the centre
and the six axial rays. Use only a stationary
window in which each can emit an identified pulse,
have it immediately returned and identify the
return. Count every attempt. Require complete
coverage, reciprocal shortest paths, resolved
service delays, stable local rates and the same
optical distances on all trials. In particular
the time on i's clock must be

    Tᵢⱼ = 2 qᵢ dᵢⱼ

with one unknown positive qᵢ per observer. Equality
of clock rates and synchronization of epochs are
unnecessary. Establish this interpretation of the
signals separately. For example, the [paired
field response](../../../openwave/row_27/shared_light.md)
does not establish these paths.

On Bernhard's ray interpretation put v = r/m.
Use .6 times the three coefficients from each pair.
In units of optical curvature radius,

    cosh dᵢⱼ = (1−vᵢ·vⱼ) / √[(1−|vᵢ|²)(1−|vⱼ|²)].

Each centre distance is D = log 2. Relative to D
the opposite distances are 2. The other distances
between outer stations are acosh(25/16)/D ≈ 1.46628.
This gives a three-dimensional realization of
the proposed timings.

Set the distance to +X equal to one for the test.
C reports ratios of its six return times to the
+X time. These give the six radii. Each outer
station i compares its five other returns with
its return from C. Multiply these ratios by the
radius of i. Intersect the distance estimates
from both endpoints. Incompatible reports fail
the test. For a relative time error e expand each
ratio by the factors (1+e)/(1−e) and its inverse.
Include uncertainties in calibration and delay
removal in that budget.

For each alternative constant-curvature plane,
project the six outer stations along radial
geodesics onto the circle of radius one. Enlarge
each distance interval by the sum of the two
maximum radial displacements. The test requires
each displacement ≤ .01. After enlargement require

* all twelve distances between different axes
  in [1.40,1.52],
* all three opposite distances at least 1.90.

The [synthetic test](test_echo_rank.py) at the
nominal times with e = .002 gives [1.4465,1.4861]
and a lower bound of 1.9760. It also passes after
perturbing each return by either sign of .002 in
fifty panels with different local rates. Those
errors test the timing reader on fixed targets.
They do not estimate the accuracy of real clocks
or of the physical ray assignment.

## 1 · Why the planes fail

Assume a simply connected space of constant
curvature, with the measured distances given by
ordinary shortest geodesics. On a two-sphere
the common projected radius must be below the
distance to the antipode. Equality would collapse
all the projected points. On any such circle
the sine of half the smaller central angle is
proportional to a function S of the pair distance
l in radius units. The cosine laws give

    plane       S(l) = l
    sphere      S(l) = sin(Rl/2)
    hyperbolic  S(l) = sinh(Rl/2).

Here R is the common projected radius in curvature
units. The proportionality factor is common to
all pairs. S increases on the possible distances.

Let θ be the least angular separation. Six points
give θ ≤ π/3. From any point at least two of the
four other-axis points are on the same semicircle
starting there. The farther is at least 2θ away.
Thus the largest other-axis S divided by the
smallest is at least

    sin θ / sin(θ/2) = 2 cos(θ/2) ≥ √3.

The least angular separation belongs to an
other-axis pair since all opposite distances are
longer. In flat and positive curvature the ratio
is at most 1.52/1.40 by the decreasing sine over
argument on [0,π/2].

In negative curvature, connect any opposite pair
through a third point on another axis. S is
proportional to an ordinary chord on the unit
circle of directions. Its triangle inequality
gives sinh(.95R) ≤ 2 sinh(.76R). The ratio on
the left to sinh(.76R) exceeds exp(.19R), hence
R < log(2)/.19. The other-axis ratio is at most

    sinh(.76R)/sinh(.70R) ≤ (.76/.70) exp(.06R) < 1.36.

The inequality uses decreasing (1−exp(−x))/x
for x positive. This too contradicts √3. A line
cannot even hold the six distinct projected points.

Thus the proposed readings would require at
least three dimensions in the stated class.
Larger spaces containing the same configuration
remain tied. Anisotropic delays, nontrivial
topology, a network of relays or a varying optical
metric need separate controls. Even these echo
ratios would not fix proper volume, a gravitational
source, a rest energy or a unique spacetime.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid
python -B -m "$p.echo_rank"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_echo_rank"
~~~
