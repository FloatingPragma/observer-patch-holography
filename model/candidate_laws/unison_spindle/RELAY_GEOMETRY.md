# Can the returning field give the observer a distance?

**The field returns. Its earliest possible effect is too small
to time directly in these records.** Take the four senders and
their twelve relay witnesses from the [two-way field comparison](ROUND_TRIP.md).
Even the largest predicted first change across 48 directed
comparisons is only 0.0434 detector standard deviations.

If those first dependencies are exact light arrivals, each
history fails a distance test. Allow half a write of timing
uncertainty and the same lags fit a three-dimensional expanding
view about the sender. They also fit a plane, steady distances
and contraction. This comparison leaves the physical dimension
and sign of expansion open.

[Lag reader](relay_range.py) · [Distances and coordinates](relay_range.json)
· [Clock test](relay_hand.py) · [All hand origins](relay_hand.json)
· [Final interval](sender_hand.py) · [Signs](sender_hand.json)
· [Lean inequalities](Fringes.lean) · [Checks](test_round_trip.py)
· [Reproduce](README.md#replay)

## 2a · What does each sender's own clock say?

Follow each hand from reset to read. A moved hand is measured at
the end of the write. All preceding silent steps are at its home.
Read the sign at its actual destination, even when this is someone
else. Use the [two-frequency hand](CLOCK.md), with low angle
$\theta=\pi/6$ per local write and high angle
$(3+\sqrt5)\theta/2$. The supplied reference proportional
to $3^{-G}$ assigns modular increment $\theta/\log 3$.
This is a calibration of the free turn.

| History | Sender | Completed hand intervals by 44 | Last reset | Read covering 44 | Read at |
|---|---:|---:|---:|---:|---:|
| L2-6093 | 317 | 4 | 18 | 61 | 309 |
| L2-7093 | 37 | 0 | preparation | 60 | 150 |
| L2-8093 | 299 | 2 | 35 | 89 | 299 |
| L2-9093 | 288 | 4 | 43 | 68 | 288 |

The last two readings are the senders' own private seal signs.
The shared active records at 0 and 319 do not contain those
private answers. The [seal test](../unison_loom/SEAL.md) checks
them against the owners' local commitments. All four final
readings are minus. For example, the hand from 37 gives predicted
plus probabilities 0.147 and 0.205 with ordinary turns or
with no free turns through 44, respectively. The reader keeps
all later turns and the same measured pulses. The independent
check follows the appointments in local slot order.

For the ten completed intervals the ordinary hand gains 0.968
natural log units over a stopped free turn. For the final four
intervals the gain over stopping only their part through 44 is
−0.692. The combined gain is 0.276. Those senders alone do
not establish that every step has the same nonzero duration.
The [larger hand comparison](README.md#2a--which-clock-predicts-the-measurements)
pools many other homes.

## 2b · Which time would light have to reproduce?

Number the sender 0 **within each table** and the three relay
stations 1, 2, 3 in [decision order](ROUND_TRIP.md). The
sender uses its three loop meters. Each relay uses both loops
on the contact carrying its decision. The active launch date
is the first loop reading at the sender. For a relay it is the
first marked loop reading one write after the decision. Thus the
local emission labels relative to write 1 are $0,k_1,k_2,k_3$.
No common time origin has been inferred.

At a source reverse its three opening signs together or flip
its one compensating pair. Hold the other decisions fixed.
Compare predicted means at every other station. The update
can spread a change by at most one corner edge per step.
For a relay this follows from the [two-loop phase
calculation](ROUND_TRIP.md#how-can-the-fresh-choice-reach-the-sender).
The minimum corner distance between the two meter sets therefore
bounds the first possible response. The calibrated calculation
finds zero earlier change and a nonzero change at the bound in
each direction. This is a sensitivity test of the instrument.
The measured differences at that precision cannot be separated
from noise. The late comparisons have much larger effects.

| History | Relay dates | From sender to 1, 2, 3 | Pairs 12, 13, 23 | Largest initial shift in noise units |
|---|---|---|---|---:|
| L2-6093 | 16, 18, 22 | 2, 2, 3 | 5, 2, 6 | .0191 |
| L2-7093 | 12, 18, 20 | 2, 3, 2 | 6, 2, 6 | .0061 |
| L2-8093 | 16, 22, 22 | 2, 3, 3 | 3, 6, 7 | .0027 |
| L2-9093 | 8, 12, 14 | 2, 4, 2 | 1, 3, 3 | .0434 |

The final column rounds up. It uses the norm of the mean
difference divided by $\sqrt3$ for the complete receiving
loop vector on that first label. A detector shared by multiple
tests contributes no extra independent trials.

## Can exact first dependence be the direct light time?

Assume the same coordinate period per matched label, one fixed
station per set of meters, immediate emission and detection on
the assigned labels and no alternative channel. Allow arbitrary
constant offsets between clocks.

**Stationary stations.** Reciprocal lags agree in both directions,
so a symmetric optical distance must equal their mean. On
6093, the 1 to 2 distance is 5 and the route via the sender is
$2+2=4$. All four tables violate a triangle by one write.
This excludes the exact point assignment in any static metric.

**Finite apertures.** A simple correction puts centre distances at
$d_{ij}+r_i+r_j$ with each aperture radius between zero and
half a period. This assumes each nearest contact lies on the
line of centres. Each violated triangle forces the intermediate
radius to be exactly one half and the three centres to lie on
one geodesic. In Euclidean or static de Sitter optical space
the shortest segment is unique.

* In the first two tables station 0 must lie between 1 and 2,
  and between 3 and 2. Then 1 and 3 lie on the same ray.
  Their distances from 0 differ by at most 1.5. Their mutual
  distance is at least 2.
* In the third table 1 and 2 would be on the same ray with
  distance at most 1.5 and at least 3.
* In the fourth table 1 lies strictly between 0 and 2.
  Its distance to 3 is $3.5+r_3$. Both endpoints have distance
  at most this large, and 0 is strictly closer. Convexity of
  distance along a straight or hyperbolic segment excludes this.

This test leaves other aperture shapes and timing assignments open.

**Comoving stations in exponential expansion.** Use a flat
expanding slicing with constant $H>0$, period $P$, $x=e^{-HP}$
and initial scale factor one. Let station $i$ start its clock
at $\delta_i$ periods, with $u_i=x^{\delta_i}$. Direct light
between fixed comoving positions must cover the same comoving
distance both ways. For two local emissions at $t_i\le t_j$
and reciprocal lag $d$, integrating the exponential optical
speed gives

$$
u_i-u_jx^d=x^{t_j-t_i}(u_j-u_ix^d),\qquad
\frac{u_i}{u_j}=F(x^{t_j-t_i},x^d),\qquad
F(a,c)=\frac{a+c}{1+ac}.
$$

These equations cannot hold on all pairs. Consider two relays
at equal sender lag $d$, unequal positive emission dates and
mutual lag at least $d$. They are 1 and 2 on 6093, 1 and 3
on 7093 and 9093. Put $a=x^{t_i}$, $b=x^{t_j-t_i}$,
$c=x^d$, $f=x^{d_{ij}}$. Multiplication of the epoch ratios
would require $F(ab,c)=F(a,c)F(b,f)$. Instead

$$
F(ab,c)>F(a,c)F(b,c)\ge F(a,c)F(b,f).
$$

The first difference has numerator
$c(1-a)(1-b)(1-c)(1-ab)$ over a positive denominator.
On 8093 stations 2 and 3 have identical sender lags and
emission dates, hence equal $u$. Station 1 would have to
assign them equal lags. It gives 3 and 6.
[Lean](Fringes.lean) checks the reciprocal relation, strict
monotonicity and triangle of epoch ratios. Equal coordinate
periods, the event placement and the light identification are
inputs. This conclusion does not extend to arbitrary time maps.

## What fits with half a period of timing uncertainty?

Give each directed arrival an independent tolerance of half a
period. This allowance differs from adding one fixed radius per
station. The [coordinate file](relay_range.json) gives explicit
examples. It uses all six distances in each fit.

Choose corrections of $\pm0.45$ to the six lags. For corrected
distances $s$, the Gram matrix about the sender has entries
$(s_{0i}^2+s_{0j}^2-s_{ij}^2)/2$. Maximize its smallest
eigenvalue over the 64 choices. Each history admits a positive
matrix. Its square root supplies three coordinates. Interpolate
the **squared** distances from the raw table to this fit until
the smallest eigenvalue reaches zero. This gives a planar fit
with the same tolerance.

In either chart the sender is at the origin. Each other
observer can translate by its own comoving vector. Let
$h=HP$ and use light speed one. For comoving distance $s$
in periods the direct travel time from local date $t$ with
zero offsets is

$$
-\log(1-hs e^{ht})/h ,
$$

with limit $s$ at zero. The explicit charts pass all twelve
directions per history at $h=0$, $+0.0001$ and $-0.0001$.
The independent check integrates the null speed. In the
three-dimensional expanding example an observer assigns range
$P e^{ht}s$ on a chosen slice. The fitted coordinates and the
expansion parameter are supplied. There is no withheld distance
prediction selecting these coordinates.

The [cycle calculation](RELAY_PERIOD.md) allows every clock
offset and bounds the largest possible change per period
under this half-write tolerance. It tests that bound on the
same four senders and twelve relay witnesses.

**A weaker implication.** If a local emission affects a station
before it replies and a response returns by the sender's write 44,
assume at most 44 periods of elapsed time from the first
opening. For fixed comoving separation $L$ in units of $P$
at launch, the outward and return intervals occupy disjoint
parts of the sender's optical budget. Hence
$2L\le(1-e^{-44h})/h$ in expansion. The [finite inequality](Fringes.lean)
uses only the order at the relay. The bounds are 22 at zero,
21.9517 at $h=0.0001$ and 0.1670 at $h=2\pi(\pi/6)/\log3$.
They are conditional upper limits, with no identified
individual light arrival.

## Do the relay hands keep static de Sitter time?

The [clock and echo theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1829)
has a useful consequence independent of the survey radius.
In a regular static patch a direct radial optical time $dP$
and clock ratio $q$ require $q=\operatorname{sech}(Kd)$
where $K=HP$ and $P$ is a central period. This follows by
eliminating the areal radius between the clock and echo
relations. Give each emitter its own centre.

Assume each matched write spans one common central static time
interval. The low angle at a stationary relay would be
$\theta q$ when the centre turns by $\theta$. The proposed
direct modular conversion gives $K=2\pi\theta/\log 3$.
Allow any positive $\theta$, even many extra turns. Since
$\cosh u\ge e^u/2\ge eu/2$ for $u>0$,

$$
\theta q\le\frac{\log 3}{\pi e d}.
$$

[Lean](Fringes.lean) checks this bound. Even reducing every
sender lag by half a period leaves $d\ge1.5$. The predicted
low angle is at most 0.086 radians. This restriction concerns
a stationary emitter and relay. It does not apply to the
comoving examples above.

Use the 93 signs originating at the twelve relay homes through
44. Keep the [measured pulses and assigned start of each
hand](LAUNCH_CLOCK.md). The ordinary equal-rate prediction gains
12.70 natural log units over the direct conversion at $\pi/6$.
Even optimizing each station's low angle independently over
its allowed interval leaves a gain of at least 5.02. Thus
the likelihood ratio exceeds 20 throughout this class.
This conditional comparison assumes the same hand frequencies,
phase calibration and placements. The centre's own sparse
signs do not determine its rate independently.

The [clock calculation](relay_hand.py) uses the same projector
derivative bound as the [earlier clock test](LAUNCH_CLOCK.md#how-the-bounds-were-calculated).
It splits each low-angle interval into 512 parts. At fixed
central angle and exact sender lags, allowing a free common
$K\ge0$ gives an outer limit of 0.63721 at likelihood ratio
20, including a check of the entire tail above 5. Both zero
and 0.0001 fit. This last calculation uses only the central
pairs and leaves the other triangle tests separate.

The [alternate launch preparation](LAUNCH_RETURN.md) selects
the first impulse at each depth. Its [static rate test](RETURN_REDSHIFT.md)
allows positive waiting and separately compares the signs
from surviving charges.

**Open comparison.** An independently timed light return or
a theorem identifying which portion of the measured response
travels on a null path would fix what the earliest detector
effect means. The present clock and field controls cannot
identify physical expansion, curvature or gravity.
