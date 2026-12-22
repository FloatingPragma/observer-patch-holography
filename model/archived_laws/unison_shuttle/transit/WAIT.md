# How much waiting makes the routes fit a spatial chart?

**A plane and a full three-dimensional chart make identical
static predictions for all five homes.** Both require at least
five or six extra receiving writes on the first 500 closes of
each settlement. With that allowance both cover every later
comparison on two starts. They miss three on the third. The
records do not select three dimensions or expansion.

[Plan](WAIT_PLAN.md) · [Reader](waiting.py) · [Coordinates and
scores](waiting.json) · [Exact lower bounds](debt.py)
· [Receiver 1279 replay](audit_waiting.py) · [Controls](test_waiting.py)

## 1 · What reaches home 0?

Home 0 reads the delivered survey at its seal on each of
four ordinary neutral L3 Shuttle settlements. Keep the
[earlier selection](RANGES.md) of homes 0, 654, 572, 1204
and 1019, in that order. That selection used paths near
label 100 on 818010. All four training histories had already
entered the [clock test](CLOCK.md). This follow-up uses
the same repairs, with no extra operations or pulses.

For source close $n$ at $i$, record the first reachable close
$F_{ij}(n)$ at $j$. Carry information along the journals and
through both sides of each appointment in recorded order.
At each close also allow information from the preceding close
of any home sharing a corner. These corner paths run in
parallel and cannot relay newly acquired information again
in the same write. This [order](ORDER.md) measures when a
route becomes available. A physical detector might respond
later or never respond.

## 2a · A conditional prediction on local clocks

Count one active write as one time unit on each local reference
clock, a modular interval of $\pi/(6\log 3)$. **Assume** aligned
origins, equal rates, fixed Euclidean coordinates with home 0
at the origin, and unit optical speed. The contacts alone give
no such synchronization. For optical time $T$, predict the first
ideal arrival label

$$
m=\min\{k\ge n:T(k)-T(n)\ge\|x_j-x_i\|\}.
$$

Allow $m\le F_{ij}(n)\le m+s$ for one integer $s\ge0$ shared
by all departures and pairs in a chart. This allowance includes
possible relay delays. It supplies no measurement of their
cause or individual durations. If the route has yet to arrive by
the last tested label $N$, require $m+s>N$. A missing arrival
supplies only this bound.

Fit each start separately using $T(n)=n$ and closes 1–500.
Cap the arrival table at 501 before extracting any training
statistic. Its digest must match the earlier clock test. For each
pair take the fastest complete lag $f$ and the largest lag $h$
across both directions, counting each missing entry only toward
$h$ with lower bound $501-n$. Since $m-n=\lceil d\rceil$, the
allowed distance satisfies

$$
h-1-s < d \le f.
$$

### How small can the allowance be?

| L3 start | Directed spread | Reciprocal spread | Line minimum | Plane minimum | 3D minimum |
|---|---:|---:|---:|---:|---:|
| 717002 | 3 | 4 | 8 | 5 | 5 |
| 818010 | 4 | 6 | 9 | 6 | 6 |
| 919006 | 3 | 4 | 8 | 6 | 6 |
| 1020040 | 4 | 4 | 8 | 5 | 5 |

The spreads give lower bounds by taking the largest $h-f$
first for ordered pairs and then with both directions pooled.
Euclidean coordinates add a stronger test. For any integer
weights summing to zero,

$$
\sum_{i<j}c_i c_j d_{ij}^2
=-\left\|\sum_i c_i x_i\right\|^2\le0.
$$

For positive products substitute $\max(0,h-1-s)^2$ for the
squared distance. For negative products substitute $f^2$.
The result bounds the sum from below. These positive lower
bounds exclude each tested allowance and every smaller one
in **any** Euclidean dimension.

| Start | Excluded $s$ | Weights in home order | Lower bound |
|---|---:|---|---:|
| 717002 | 4 | 1, 1, 0, −1, −1 | 5 |
| 818010 | 5 | 1, 1, 0, −1, −1 | 10 |
| 919006 | 5 | 5, 5, 0, −4, −6 | 14 |
| 1020040 | 4 | 1, 1, −1, 0, −1 | 23 |

On a line, enumerate all orders up to reflection, even allowing
coincident points. Each order gives difference inequalities
with integer bounds. Tighten each strict bound by one sixth.
Any feasible simple cycle containing a strict edge had integer
slack of at least one and has at most five edges. Tightening
therefore preserves feasibility. A negative cycle check decides
each order exactly.

The [saved placements](waiting.json) attain the stated minima
with distinct points. A numerical search sought margin from
the distance bounds on the plane and in space. After rounding
to units of $1/200000$, [integer checks](debt.py) verify all ten
squared distances and a nonzero minor of the requested dimension.
The proof of minimality uses the exclusions above. It requires
no claim that the search maximized margin.

## 2b · Do the intervals keep working?

Use all 20 ordered pairs on each later close 501–900. Keep
the positions and allowances fixed. The 514 active writes on
818010 leave no full later test. The control uses the earlier
minimum and maximum lag for each direction separately. For
example, on 717002, home 0's static 3D predictions for the
four other homes are 9–14, 5–10, 6–11 and 6–11 writes after
departure.

| Start | Training complete / censored | Later complete / censored | Control mean width | Later control misses | Later plane and 3D misses each |
|---|---:|---:|---:|---|---|
| 717002 | 9819 / 181 | 7821 / 179 | 3.45 | 4 early | 3 early |
| 818010 | 9823 / 177 | — | 3.70 | — | — |
| 919006 | 9821 / 179 | 7819 / 181 | 3.65 | 9 late | 0 |
| 1020040 | 9820 / 180 | 7825 / 175 | 3.75 | 1 late | 0 |

Widths count allowed arrival labels inclusively. Every static
training interval covers its observation. All static censored
entries remain compatible. Each complete miss is exactly one
write outside the interval. The line covers all later readings
but allows nine or ten labels. The plane and space allow six
or seven. The order control makes narrower predictions. Counts
share paths and clocks and supply no independent trial rate.

### Could the same observer infer growth?

Keeping the 3D placement and allowance, supply
$T(n)=n+\epsilon n^2/200000$. For unit local proper intervals,
the conformal interpretation gives
$a(n)=1/(1+2\epsilon n/200000)$. Use $\epsilon=-1$ for growth
and $+1$ for contraction. The reader compares integer squares
to find the first receiving close. It leaves the journal clocks
unchanged.

On the first three starts both alternatives reproduce every
static interval, including misses, on all available labels.
On 1020040 the growing conversion shifts 878 training intervals
without a miss. The shrinking conversion shifts 1,148 and fails
on 34 complete arrivals that were late and one censored entry.
Later on that start the growing conversion shifts 4,800 intervals
and misses 34 early. The shrinking conversion shifts 2,400 and
misses 79 late. Every complete miss is one write.

These failures concern the two supplied conversions at the
same coordinates. Other placements or clock calibrations remain
open. Distinguishing expansion from the arrival of new information
requires an independent comparison of measured signals and ranges
on these clocks. The intervals supply no calibrated depth for
a moving particle, gravitational response or continuum limit.

## Replay

Run from the repository root. The first command reads the four
delivered surveys at 0. The second checks the stored inequalities
and placements, with the archive arguments also verifying the
training bounds. The third works backwards from receiver
1279’s survey and checks both table hashes, the minima and all
six forecasts. Numerical optimizers may select different
placements. Use the saved integers to verify the quoted fit.

~~~sh
p=model.candidate_laws.unison_shuttle.transit
set -- ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010 ../runs/shuttle-L3-919006 ../runs/shuttle-L3-1020040
python -m "$p.waiting" "$@"
python -m "$p.debt" "$@"
python -m "$p.audit_waiting" "$@"
python -m pytest -q model/candidate_laws/unison_shuttle/transit/test_waiting.py
~~~
