# Why the first chart failed the detector check

**A model of journal delivery can get a measured signal wrong.**
A first three-dimensional chart respected every selected timing
interval. Even allowing two full periods for a loop response
left 90 reports out of reach of *every* holder. Under the
specified meter calibration at least 21 have evidence for an
effect above 0.1, as a bound on the group. This prompted the
[construction with timed appointments](CUTOFF.md).

## 1 · Two different lags

D is the first parent import lag. Each home commits to its
own and its three neighbours' preceding roots. Reversing
a hand sign with all other payloads held fixed is a
[check of these lags](cutoff_replay.json).

W counts a more permissive route. A possible influence can
pass through the ordered appointments or to every holder of
a shared corner per write. We test both interleavings of disjoint
services. In the first chart a direct flight can arrive at any
label between W and D inclusive. Earlier labels count as misses.
The interval is a hypothesis about processing and waiting.
Neither end is a measured light time.

## 2b · Calibrate once and count the early forecasts

Take the leading three eigenvectors of the doubly centred
matrix of minus half the squared D on L2-6093. Use a common
factor \(\sqrt{320/3}\), choose axes by the polar factor of
rows 0, 244 and 256, and leave the individual radii free.
The stationary scale interval is approximately (3.825, 5.380].
Round its midpoint to the nearest half, 4.5. Round the sites
once at resolution 0.00001. Keep these sites on all four
settlements. These share the same parent graph. Only the
appointment orders, recorded measurements and lengths vary.

For each launch s and lag k integrate the proposed optical
periods \(q^{s-1},\ldots,q^{s+k-2}\). The [integer comparison](cutoff_atlas.py)
checks every required lower and upper inequality by monotonicity.
An [independent test](test_cutoff_events.py) checks prefix sums
including truncated absences. All three clocks fit the intervals.
Among the 32,380,000 ordered launches with completed imports
the numbers predicted exactly at D are as follows.

| q | Exact | Fraction |
| ---: | ---: | ---: |
| 0.999 | 1,784,280 | 5.51% |
| 1 | 1,527,360 | 4.72% |
| 1.001 | 1,277,520 | 3.95% |

All other predictions precede the journal import. Another
4,572,960 launches lack a completed import and stay out of these
fractions. These are correlated comparisons of a deterministic
parent graph. No statistical preference for growth follows.
An intrinsic round surface at scale 4 also fits the stationary
bands with the supplied face directions. A cyclic shift of
the home addresses by 160 fails at every scale.
[All margins and controls](cutoff_atlas.json).

### Tightening the band to two early writes

Even an arbitrary number of fixed Euclidean coordinates cannot
give every direct flight at most two writes of advance over D,
with the [common arrival cutoff](CUTOFF.md).
The [four stations](cutoff_dimension.json) form opposite pairs
(0,163) and (126,314) of lag 20 with all four cross lags 11.
For each station i use the respective neighbour 64,160,121,317.
This neighbour has lag 21 to i's partner j. A packet at 1
reaches i by 2 and misses j at 19. The corresponding packet
on the other side at 18 reaches j by 19 and misses i at 35.
Thus \(M_i=C_i(35)-C_i(2)<2d_{ij}\).

Alternate over a cross pair at labels 2,13,24,35 and repeat
from the other side. With x and y the two opposite distances,
each cross length d satisfies \(6d\le M_i+M_k<2(x+y)\).
Hence \(4d^2<x^2+y^2\). But the four squared cross lengths
sum to at least \(x^2+y^2\), since their excess is the squared
norm of the difference of the two pair sums.
[Lean inequalities](Cutoff.lean). This excludes one narrow
interpretation of delivery. Longer waiting remains possible.

## 2a · Compare a different detector on the same clock

The [loop comparison](PHASE_COPIES.md) tests subsequent
trace readings against fresh fair choices on the same
settlements. For each of the 480 seams and 162 corners,
some holder is at least 1.266 from *both* ends in the first
chart. Even the longest single period in these runs is shorter.
If every holder measures locally and choices can affect
only reachable outcomes, all corner reports would be invariant
under the continuing words. The 269 groups with guaranteed
continuation give a log test value of 31.30 against this
hypothesis. The preceding control gives −0.51. This is the
same experiment reused.

Now grant the entire time from the opening of write t through
the close of t+1. Use [legal reversals](phase_radius.py) of
individual odd choices away from home 0 on those continuing
writes. For each (sphere, write, corner), choose the seam
maximizing the distance from its closer end to the farthest
holder, breaking ties by address. Include only a changed
circulation. Selection uses no measured trace magnitude.
Check even the clock with the largest budget at that write.
A single common meter at the mean site and a favourable
choice of the nearest holder are separate alternatives.
[Reader](cutoff_response.py) · [Measurements and bounds](cutoff_response.json).

| Position required to hear the change | Out of reach | Lower count above 0.1 |
| --- | ---: | ---: |
| Farthest holder | 2,542 | 996 |
| Mean of the holder positions | 507 | 188 |
| Nearest holder to either end | 90 | 21 |

For example on L2-6093 at 40, reversing seam 281 between
277 and 279 changes the computed circulation at corner 97
by −1. Even the nearest holder is 4.656 units away. The
calculation asks how the conditional mean would change.
Only one outcome was measured.

The [noise bound](phase_brightness.py) uses four independent
quadratures of variance three per report. For circulation change
n, the mean change in Euclidean norm is at least the old mean
norm times \(2\min(|\sin(n/18)|,|\sin(n/12)|)\).
Thus a small response caps the old squared mean. Allow the
full squared norm 13 for k exceptions assigned to the
tightest caps. The sum of the squared measurements divided by
three has a noncentral chi-square law with four degrees of
freedom per address. Increase k until the upper tail reaches
0.0025. This is conditional on the calibrated rotations,
choice history and meter independence. Each panel is retrospective.
The [second implementation](test_cutoff_events.py) replays all
90 favourable cases with integer load updates. The bound
does not identify which specific reports carry the effect.

## Why the route list changed

Across the four histories 2,072 of 7,807 distinct
(sphere, seam, corner) responses in this test leave some
holder beyond a single W step. Ordered contacts can feed the
loop in the same pass. Allowing appointments *followed by*
shared copies covers all these changes. At the smaller scales
admitted by this wider menu, the two-period test leaves just
two nearest-holder cases and no positive lower count.
Changing the menu affects both the [clock test](CUTOFF_CLOCK.md)
and any inferred scale.

A possible step still need not be reciprocal. On L2-6093
31 ordered pairs have a one-step path but no reverse within
two. Treating all these permissions as actual flights while
keeping the reverse misses is inconsistent with reciprocal
distances and aligned boundaries over the same two periods.
The [new chart](CUTOFF.md) keeps only the opposite misses.
It pays for each intermediate contact explicitly and makes
no claim to recover the complete list of physically impossible
flights. This change in assumptions is essential.
