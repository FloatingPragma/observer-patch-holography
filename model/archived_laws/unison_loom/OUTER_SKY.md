# Can a different clock rescue an outer shell?

**2b · Shared history.** A change of clock alone cannot account
for the dependence we see if all the selected sources and
listeners are local and comoving in the outer quarter of a
de Sitter ball. The comparison at 0.60 of the horizon radius
is inconclusive. The screen coordinates could instead label
extended measurements, or the observations could involve
smaller radii. This test does not establish expansion.

**2a · Measurements.** After settlement, receivers 0 and 319
compare the same [four 320-home journals](manifest.json).
They try to identify three repairs per journal from distant
loop readings through origin write 44. The recorded combination
ranks fourth among 4,096 equally weighted alternatives on the
outer-quarter test. This is a retrospective test of shared
measurements. It needs no surface field, tick duration,
Planck calibration, opening synchrony or rate match between
the hand and the optical clock.

[Plan](REPLY_PLAN.md#can-a-change-of-clock-alone-restore-causal-contact)
· [Calculation](outer_sky.py) · [Scores and detector addresses](outer_sky.json)
· [Independent checks](test_outer_sky.py) · [Lean](LateSignal.lean)

## What a finite signal would require

Consider the [flat expanding chart](SKY.md#step-3--an-inside-reading-with-a-specified-clock)
about one proposed observer. Let \(R=c/H\) and \(a\) be its
horizon radius and scale factor. Use units with light speed
one. At each repair emission S compare the source with the
comoving position of a prospective listener. Measure the
separation d **at S** in units of R. No simultaneous reading of
both events is claimed. These positions belong to the hypothesis
being tested.

For any causal path reaching that listener at a finite time T,
\[
 d\ \le\ \frac{a(S)}R\int_S^T\frac{dt}{a(t)}
       =1-\exp[-H(T-S)] <1 .
\]
The equality uses constant positive H over that flight. Relays
and waiting cannot enlarge the integral. A reading before the
choice cannot be caused by it either. The argument works for
any assignment of finite times with the required causal order.

Let r and s be the two radii at emission and u the cosine of
their angular separation. If both radii are at least b and
C is a lower bound on the unit chord between their directions,
\[
 d^2=(r-s)^2+rs(2-2u)\ \ge\ b^2 C^2 .
\]
Hence \(bC\ge1\) precludes a finite causal path.
[Lean](LateSignal.lean) checks this last implication in
`outer_chord` and `outer_unreachable` given the distance formula,
angular certificate and positive unused fraction of the null
budget. It proves neither the calibration nor the attribution
of an effect to a particular source.

The comparison allows a different emission time for every
choice. For a detector to enter the test the bound must work
against **every** hidden choice in that history. The physical
premise is that both radii meet the threshold at **each** such
emission. Initially comoving sites with both radii above the
threshold satisfy it as their separations from the centre grow.
The conclusion does not apply to sites held at fixed physical
radius or to an arbitrary moving receiver.

## Which reports enter

Use the [verified reversible allocations](LATE_SIGNAL.md)
at writes 8–22. The two-visit transfer changes cancel, and
changing the allocation preserves the other transfer amounts,
access to the test and the stop. Start with corners at least
two edges away from every candidate seam. As in the
[bearing test](bearing_budget.py), allow the entire pair of
source triangles and both the round map and the rank-three
carrier map. Their directions are hypotheses about where
local measurements are made.

Bound u by the largest vertex dot product if all three are
strictly negative. Normalizing a convex combination can
only make a negative dot product more negative. Otherwise
use the perpendicular projection bound from the bearing test.
Subtract \(10^{-6}\) from a positive projection bound, flooring
at zero, and add \(10^{-6}\) to the upper cosine bound before
converting to a chord. The [second calculation](test_outer_sky.py)
maximizes the dot product directly over the interior, sides and
vertices, and verifies the bounds on both maps.

Choose the three launches with the most common eligible
listeners at b = 0.75. Break ties in enumeration order. This
uses addresses and geometry. It sees no scores, allocation
values or loop outcomes. Reveal the other allocations. Hold
this triple fixed for the other thresholds. Compare all eight
forecasts with the same measured loop quadratures per history,
using the [shared settings and score](LATE_SIGNAL.md#which-information-does-the-predictor-get).
A second implementation of the response recovers the ranks.

| Sphere | Launch writes | Eligible corners at 0.75 | Recorded rank of 8 |
|---|---|---:|---:|
| L2-6093 | 12, 16, 18 | 18 | 2 |
| L2-7093 | 18, 18, 20 | 34 | 2 |
| L2-8093 | 8, 10, 16 | 48 | 1 |
| L2-9093 | 8, 12, 14 | 30 | 1 |

| Minimum radius in R | Four-channel readings | Rank of 4,096 | Rank of 512 without 6093 |
|---|---:|---:|---:|
| 0.50 | 0 | 4,096 | 512 |
| 0.60 | 2,684 | 520 | 74 |
| 0.75 | 5,720 | 4 | 2 |
| 1.00 | 10,296 | 4 | 3 |

The null requires fresh fair choices, invariant settings and
no dependence of the selected outcomes on the hidden choices
given those settings. In particular, shared records used to
condition the comparison must not create a correlation between
choices and detector noise. These are hypotheses of the
[assignment test](LATE_SIGNAL.md). The exact upper tail at 0.75
is 4/4,096, at most 0.003907 after a factor of four for the
thresholds. Omitting 6093 gives 2/512 before correction.
At 0.50 even antipodes could only reach the boundary of the
strict numerical mask, so the empty control is expected.

These are overlapping comparisons on previously studied records.
The correction covers these four thresholds alone. This is
evidence against a joint placement. It identifies no individual
flight or radius. In particular, it leaves open a holographic
interpretation in which a screen corner is a distributed bulk
observable. A useful such interpretation must predict the same
remote responses and an independent comparison of clock rates
or ranges.
