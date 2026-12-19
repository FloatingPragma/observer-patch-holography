# Can the settled records weigh a ball?

**The two receivers agree on the counts. The counts alone leave
the area at fixed proper volume undetermined.** Neither order of
active closes on Unison Thread is the literal three-dimensional
population in OPH's counting theorem. A [fourth-neighbour proof](Rim.lean)
and a one-step comparison settle this for both proposed readings.
A reconstructed population with different events remains possible.
The final repair law is open.

[Plan](PLAN.md) · [Inputs](view/hashes.json) · [Results](results.json)
· [Reader](read.py) · [Area and counterexample](RIM.md) · [Tests](test_read.py)

## 1 · 2b · What the receivers agree on

Use the three ordinary L3 spheres from the [157 settlement](../compass/README.md).
There are 1,280 homes and respectively 622, 75 and 1,400 active writes.
At seal, 0 and 1279 independently receive the reports. Each home uses
$\pi/(6\log3)$ per active write. Work in units of one such write.
Equal labels match protocol stages. Physical simultaneity, elapsed
time away from the anchor and the speed of any signal need separate tests.

Count a distinct pair (origin, active close) once. Exclude initialization,
receipt copies, delivery and seals. Use each of 0 and 1279 as the anchor
separately. For an event $E$ obtain the last anchor close $p$ before or
equal to it in the chosen order, and the first anchor close $f$ after or
equal to it. Include waiting. If a bound is missing within the active
history, no complete anchor diamond here contains $E$.

* **Previous version.** Each close reads the preceding closes at home
  and three neighbours. For an origin at graph distance $k$ the bounds
  at label $j$ are $j-k,j+k$ when present. The
  [receipt-shell result](../../../../Lean/Geometry/ObserverReceiptShells.lean)
  explains why this is a hop count. The [collector](collect.py) checks
  both shortest paths and expansion by recorded neighbours.
* **Contacts.** Use the [recorded appointment order](../optical_order/README.md).
  At each slot allow the pair to exchange access to both pasts, even
  for a visit with no transfer. This measures opportunities for influence.
  A detected pulse or a light cone would be an additional finding.
  Sweep forwards for $p$ and backwards for $f$. The independent
  [layer traversal](../radial/order.py) on 0's delivery and
  [queue traversal](../radial/queue_check.py) on 1279's delivery agree on
  both bounds for every close and both anchors.

## Why the source-net theorem cannot yet supply the calibration

In the [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
§ *Counting gives volume and duration*, the journal stores screen
reports. The four-dimensional count uses reconstructed events. The
[covering theorem](../../../../Lean/Geometry/SourceNetCausalCone.lean)
requires all steps of length at most $a$ in a spatial population
covering a convex region to radius $h<a/2$. A layer lasts $\Delta=a/c$.
[weighted_alexandrov_error](../../../../Lean/Geometry/SourceNetVolumeError.lean)
uses cells partitioning the region up to null sets, cell volumes $v_s$,
assignment errors at most $H$, and an interior ball of radius
$Ka/2+H$ for $K$ steps. It bounds the error in $\Delta\sum v_s$ over
the events. The count clock uses a common weight and controlled errors
under refinement. [SourceCountClock](../../../../Lean/Time/SourceCountClock.lean)
cancels that common weight in ratios.
[SourceNetConformalRecordDensity](../../../../Lean/Geometry/SourceNetConformalRecordDensity.lean)
preserves order under a layer rescaling and uses weights
$\sigma_j^4\Delta v_s$ in the expanding case. Agreement on a list of
closes does not assign those weights.

**Structural follow-up after the planned count diagnostic.** Try to
identify each home directly with a fixed source site and one write with
one layer. Two necessary conditions fail, independently of the weights.

1. For $K\ge1$ the buffer includes the sphere of radius $a/2$ about
   the anchor $s$. In any unit direction $e$, cover $s+(a/2)e$ by a
   site $p$. Then $\|p-s\|<a$ and $\langle p-s,e\rangle>0$. Three
   peer displacements cannot suffice in three dimensions. Choose
   $e$ perpendicular to two and choose its sign against the third.
   [fourth_peer](Rim.lean) proves this directly from OPH's cover
   with that buffer. Every previous-version peer list has degree three.
2. Across one layer the distance test is symmetric in the two sites.
   For each anchor and every $t=22,\ldots,T-1$ compare access from
   anchor $t$ to home $j$ at $t+1$ with access from $j$ at $t$ to
   anchor $t+1$. These are $p(j,t+1)\ge t$ and $f(j,t)\le t+1$.
   At least one home disagrees **on all 4,062 anchor steps**.
   On each start 0 at 22 reaches 1 by 23 via home 3, whose three
   appointments on write 23 are with 0, 1 and 2 in that order.
   The reverse comparison fails even allowing alternate paths.
   The three direct peers pass both ways. Slot ordering gives
   additional paths that can be one-way within that write.

This excludes those two identifications with the theorem's exact
population. It says nothing against a different effective event net,
a moving frame, a coarser layer or a dynamical spacetime.

## 2a · Can equal counts approximate a stationary measure?

Let $D(a,b)=\#\{E:p(E)\ge a,\ f(E)\le b\}$ include both tips.
Set $N_t(r)=D(t-r,t+r)$. At a stationary anchor with uniform time,
stationary directed travel times $d_+,d_-$, waiting and stationary
positive spatial measure $\mu$, the continuous prediction is

$$
 M(r)=\int(2r-d_+(x)-d_-(x))_+\,d\mu(x).
$$

The integrand is the available time at $x$. This allows unequal
travel times, lapse and spatially varying stationary density. It
requires the order bounds to describe causal accessibility. It gives
convexity in $r$ in any dimension. For counts $x,y,z$ at three
successive radii, suppose each true mass lies in
$(1\pm\epsilon)w$ times its count with common $w>0$. Convexity implies
[the necessary bound](Rim.lean)

$$
 \epsilon\ge\max\left(0,\frac{2y-x-z}{2y+x+z}\right).
$$

For a second control in unbounded flat 3+1 dimensions with geodesic
anchor, constant proper density and unit speed, the volume is
$2\pi r^4/3$. At 4 and 8 the analogous necessary tolerance is
$|16N_t(4)-N_t(8)|/(16N_t(4)+N_t(8))$. The flat test adds material
assumptions. Neither tolerance estimates curvature.

Use $22\le t\le T-16$ and radii 1 through 16. The table reports
contact counts. Each centre contributes 14 triples. The two percentages
are the maximum necessary tolerances from these local tests. The last
column counts empty rectangles of width one below.

| L3 start | Anchor | Centres | Convexity violations | Convex | Flat | Empty |
|---|---:|---:|---:|---:|---:|---:|
| 1573001 | 0 | 585 | 1,333 | 9.56% | 46.81% | 10/3,575 |
| 1573001 | 1279 | 585 | 1,433 | 10.37% | 50.45% | 17/3,575 |
| 1573002 | 0 | 38 | 150 | 11.11% | 44.47% | 4/293 |
| 1573002 | 1279 | 38 | 111 | 5.41% | 44.28% | 0/293 |
| 1573003 | 0 | 1,363 | 1,533 | 8.18% | 48.00% | 1/8,243 |
| 1573003 | 1279 | 1,363 | 1,512 | 8.35% | 46.06% | 0/8,243 |

On 1573002 at 0 and $t=29$, the counts at 4, 5, 6 are
388, 935, 1,108. They require $\epsilon\ge1/9$. Both the
[low and high load selections](../compass/LATE_PLAN.md) include
violations on every start at both anchors. These overlapping windows
are deterministic comparisons, with no sampling significance attached.
The previous-version answer is exactly
$\sum_j(2(r-k_j)+1)_+$ for graph distances $k_j$. It passes convexity,
has flat tolerances 45.25% and 43.15% respectively, and is identical
in every complete window for a given anchor. It cannot by itself
track changes of the [measured electrical cost](../compass/LATE.md).

## Occupied rectangles

The count in $p\in[l,u)$ and $f\in(a,b]$ is
$D(l,b)-D(u,b)-D(l,a)+D(u,a)$. Nonnegativity follows by
inclusion and exclusion for every order. Here $l=t-r-h+1$,
$u=l+h$, $b=t+r+d+h-1$, $a=b-h$. Use every complete window
starting at centre 22, $r=2,4,8$, $d=0,1$ and widths $h=1,2,4$.
Placing the four tips exactly at their clock labels gives flat volume

$$
 V_4=\frac{\pi}{12}h^2\left(6(2r+d+h-2)^2+h^2\right)
$$

by differencing $\pi(b-l)^4/24$ at those cuts. The diagonal at
$p=f$ has just the single anchor event per label. For 0 on
1573001, $r=4,d=0,h=1$ gives zero events at 74 and 107 at 178
for the same predicted $295\pi/12$. Every regular positive-density
radial chart in the [specified domain](RIM.md) gives positive mass
to the first cell. No positive reweighting of its events can make
that exact. With $h=2$ the same family ranges from 71 to 238 for
$1552\pi/12$. All width-two and width-four cells are occupied in
both orders. In the previous-version control, odd $f-p$ is impossible,
accounting for every empty cell. Discrete resolution, censoring of
signals and finite sampling need their own bounds before a continuum
claim. An empty bin cannot exclude a noisy sample of positive mass.

## Reproduce

Use the [Thread environment](../REPLAY.md) from the repository root.
The first block needs only the included compact views.

~~~sh
set -e
p=model.candidate_laws.unison_thread
d=model/candidate_laws/unison_thread/nested_volume
python -m "$p.nested_volume.read" | diff "$d/results.json" -
python -m pytest -q "$d"
(cd Lean && lake build Geometry.SourceNetVolumeError && lake env lean "../$d/Rim.lean")
~~~

For the full [157 replay](../compass/REPLAY.md) with its pinned Collider
checkout, run the following or point the collector at the existing
verified full archive. The collector checks the manifest, every L3 file,
the repair audit and both seals through [late.deliveries](../compass/late.py).

~~~sh
work=$(mktemp -d)
python -m "$p.compass.archive" run ../large-defect-collider "$work/full"
python -m "$p.nested_volume.collect" "$work/full" "$work/view"
diff -qr "$work/view" "$d/view"
~~~

The two histogram axes are $p-1,f-1$. In the JSON, *bounded* counts
closes with both bounds, *convex* lists $t,r,x,y,z$ and *flat* gives
$t,N_t(4),N_t(8)$ at the respective maxima. *at8* gives extrema.
Each *cells* row lists $h,r,d$, windows, empty count, first minimizing
label, minimum, first maximizing label, maximum, then $12V_4/\pi$.
The separate *support* rows list transitions, asymmetric transitions,
outgoing-only and incoming-only pair counts, then the first witness
label, peer and outgoing indicator.
