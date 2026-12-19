# Can the same chart carry a measured charge?

**Yes for the 190 sampled closes, with a seven-write allowance.
Both a plane and three-dimensional space work.** The coordinates
predict later contacts less well than a rule using only previous
delays. The tested expanding chart fails at a single close for
every waiting allowance. No dimension or expansion rate is
identified by this comparison.

[Recorded journey G](CARRIERS.md) · [Station positions](waiting.json)
· [First plan](RAYS_PLAN.md) · [Bracketing closes](rays.json)
· [Extra waits](EXTRA_PLAN.md) · [Coordinates and exclusions](extension.json)
· [Exact verification](audit_extension.py) · [Finite argument](Reach.lean)

## 1 · The question home 0 can ask

On ordinary neutral L3 start 1020040, home 0 can follow one
positive sign through the delivered transaction words from
its close 561 to home 1019 at that home's close 750. It
receives the common survey at its seal, version 4176.
Receiver 1279 verifies the same journey at version 4172.
These are two copies of one settlement. Each active write
on its origin's reference counts $\pi/(6\log 3)$.

We chose this passage after the [electric comparisons](CARRIERS.md).
Among the two starting at home 0, it alone cleared both
planned path tests. The reversal result is sensitive to
which tests share the error budget. The geometric check
uses the transaction words regardless of that choice.

On each of the 190 closes at 93 distinct homes, find the
last close of each of the five stations able to reach it and
the first close of that station it can reach. Use the same
[contacts and one parallel ring step](ORDER.md) in both
directions, restricting the search to labels 1–900.
[Forward and backward traversal](rays.py) gives 1,900 labels.
[A second traversal](audit_rays.py) on the 1279 survey
reproduces all of them. An available path describes a
possible dependence. There was no beacon at each close.

## 2a · What one chart must explain

Take the fixed five-station [fits](WAIT.md) from labels
1–500. Assume equal rates, aligned origins, unit optical
speed, a prescribed optical time $T$ and stationary positions
for homes. A charge can move between homes. Give a single
position to a home across all visits. Keep 0 at the origin.
At the visited close $t$ let $l$ and $f$ be the bracketing
station labels and $d$ the distance to that station.

For every directed departure the first path is hypothesized
to arrive between the first direct optical close and $s$
receiving writes later. The departure at $l$ reached the
visit by $t$, and the departure at $l+1$ had yet to do so.
The return reached the station at $f$ and missed at $f-1$.
Consequently

$$
\max\{T(t-s)-T(l+1), T(f-s-1)-T(t)\}<d
\le\min\{T(t)-T(l),T(f)-T(t)\}.
$$

We only test these comparisons for the sampled visits.
Also require that a path through successive positions has
speed strictly below one over each interval. In the static
charts $T(t)=t$. The speed check is equivalent to requiring
each step length to be less than one. A straight segment
between the two sampled times then supplies a possible
timelike interpolation. No intermediate position, velocity
or proper time is thereby measured.

### Why five and six fail

Write $a$ for station 572 and $b$ for station 654. On the
visit to home 195 at 591, the last departure from 0 is 590,
and the first returns to 572 and 654 are 596 and 606.
At five writes its position $p$ must have

$$
\|p\|\le1,\quad \|p-a\|\le5,\quad \|p-b\|>9 .
$$

For $j,k\ge0$ with $j+k>1$, upper bounds $r,s'$ on the
first two distances imply

$$
\|p-b\|^2\le \|b\|^2+jr^2+k((s')^2-\|a\|^2)
 +\frac{\|ka-b\|^2}{j+k-1}.
$$

[The Lean proof](Reach.lean) completes a square in a real
inner product space. The [integer check](extension.py)
uses the saved positions and clock bounds. At $j=7,k=1$
the right side is less than 80.730 in each static chart,
contradicting a squared distance above 81. This one visit
already rules out five, even with no motion condition.

With six writes the last lower bound becomes 8. The sign
moves from 197 at 589 to 195 at 590. On its return to 197
at 607 it can reach station 572 by 610. Hence fixed home
197 is within three of 572. The step to 195 would put
195 within four of 572. Apply the same bound at 195 with
$r=1,s'=4,j=31,k=8$. The upper bound is less than 63.381
in both charts, contradicting a squared distance above 64.
This exclusion uses the repeated addresses. It holds even
if the step may travel **at** the limiting speed.

### A particular growing chart

For $T(t)=t-t^2/200000$ the first returns from 197 at
607 to 0 and 572 occur at 609 and 610. Thus the two
distances sum to at most $1.98784+2.981745=4.969585$.
The fixed distance between those stations exceeds 4.97516.
The triangle inequality fails regardless of how long a
relay may wait. This chart also missed 34 later station
comparisons. The exclusion is specific to these coordinates,
time conversion and interpretation of reachability.

### Positive constructions at the minimum

[Search](extension.py) uses a squared penalty for interval
and speed violations. It keeps the five stations fixed,
rounds in units of $1/200000$ and separates coincident
addresses on that grid. The largest separation adjustment
is three grid units. There is no measured minimum size.
[Verification](audit_extension.py) uses integer squares and
flight ceilings on the final positions. It checks all 1,900
directed bounds in each placement. The solver need not
have found any particular optimum.

| Frozen stations | Wait | Range checks passed | Steps at or above speed one | Largest step |
|---|---:|---:|---:|---:|
| Plane | 6 | 1,900 | 39 | 1.875745 |
| Space | 6 | 1,900 | 94 | 7.476236 |
| Plane | 7 | 1,900 | 0 | 0.997757 |
| Space | 7 | 1,900 | 0 | 0.997554 |

The six-write counts describe specific placements found
without a motion condition. The proof above excludes zero
violations at six. It does not minimize the count. Seven
is the exact minimum with motion **for each of the two
fixed station fits**. Other positions, clocks and decoders
have their own tests. In particular, changing the sign of
a charge is never used to make a trajectory continuous.

## 2b · Does the chart predict later observations?

Freeze both seven-write placements. For each of the 91
visited homes outside the stations, forecast the first
available path to each station at every later departure.
Take the ceiling of the distance through seven labels
later, eight possible labels inclusive. The control uses
the minimum and maximum delays to that station on the
actual passage visits. The charge need not still be there.
These are predictions about the homes' records.

[First plan](LATER_PLAN.md) · [First window](later.json)
· [Second plan](CONTROL_PLAN.md) · [Second window](control.json)
· [Forecasts](later.py) · [Independent replay](audit_later.py)

| Departure labels | Rule | Mean labels allowed | Early | Late | Pairs ever missed out of 455 |
|---|---|---:|---:|---:|---:|
| 901–1300 | Plane | 8 | 1,669 | 0 | 40 |
| 901–1300 | Space | 8 | 452 | 0 | 25 |
| 901–1300 | Earlier visits | 1.174 | 10,211 | 17,276 | 364 |
| 1401–1800 | Plane | 8 | 1,752 | 0 | 29 |
| 1401–1800 | Space | 8 | 440 | 0 | 15 |
| 1401–1800 | Earlier visits | 1.174 | 10,590 | 17,494 | 359 |
| 1401–1800 | Earlier visits with allowance | 6.831 | 0 | 0 | 0 |

All 182,000 thresholds in each window were observed before
its cutoff. The two charts predict different intervals on
230 pairs. The earlier-visit control missed by at most three
labels each way on the first window. **After** seeing that
result, we widened its intervals by three each way, with
a lower limit of one. We assessed that choice only on the
second window. Both windows come from a familiar history,
with dependent observations. Receiver 1279 verified the
364,000 labels and all scores.

The three-dimensional fit makes fewer errors than the
plane. A rule without coordinates covers more observations
with narrower intervals on average in the second test.
Neither placement earns an inference of spatial dimension.
No single pair has a delay spread above three in either
window. Different charts remain possible.

### What is still missing

These records permit a conditional motion description on
the sampled closes and an independent electric comparison
on that same sign. The [conditional focusing inequality](CARRIERS.md)
also needs calibrated physical flux, stress and optical
balance on the identified apertures. The timing comparison
does not supply those premises. A test using the actual
arrival of a measured disturbance rather than the first
available route would supply different information.

~~~sh
p=model.candidate_laws.unison_shuttle.transit
u=../runs/shuttle-L3-1020040
python -m "$p.rays" "$u"
python -m "$p.audit_rays" "$u"
python -m "$p.extension"
python -m "$p.audit_extension"
python -m "$p.later" "$u"
python -m "$p.later" "$u" --second
python -m "$p.audit_later" "$u"
python -m pytest -q model/candidate_laws/unison_shuttle/transit/test_extension.py
~~~
