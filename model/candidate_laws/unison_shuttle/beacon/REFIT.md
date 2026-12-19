# The cone comparison allows a new placement in either dimension

**Both charts can keep every nearby reporter within one write of its
source.** Reassigning the 91 nonstation homes preserves all 1,900
directed bounds and 189 timelike steps along passage G. On later
records the space assignment misses 46 and 38 thresholds. A short
contradiction below proves that *every* static Euclidean placement
retaining the original five-write station calibration misses some
later readings, even in more dimensions.

[Integer certificates and records](refit.json) · [Search and verification](refit.py)
· [Cone comparison](CONE.md) · [Original assignments](../transit/EXTENSION.md)
· [Finite proof for both pairs of paths](Station.lean)

## 1 · Same settlement and clocks

Use the L3-1020040 record delivered to 0 and checked at 1279. The
comparable labels are the local active closes, one reference interval
$\pi/(6\log 3)$ per write. Assume aligned origins, equal rates and unit
speed. G is the positive sign recorded at home 0 on 561 and at 1019
on 750. Its 93 visited addresses include two stations. Keep the five
station positions from the corresponding plane or space fit throughout.
Use both previously studied later windows. Their earlier scores were
known in this follow-up.

**Two waiting allowances.** The [first 500 station labels](../transit/WAIT.md)
used at most five writes of waiting to calibrate the stations on this
history. The comparison from the visited homes permits seven writes
of waiting. A third condition here limits a local response distance.
These are separate constraints. A measured first available path is
interpreted as an upper bound on distance throughout. The archives
contain no emitted calibration pulses for these path bounds.

## 2a · A stronger local condition

Keep the original latest departure and earliest arrival inequalities
at all 190 visits and the same position on every revisit. Keep all 96
positions distinct. Require distance less than one on **all 322 pairs
of placed homes sharing a corner**. These are exactly the 644 ordered
pairs in the cone comparison, including those with no odd split.
They are determined by the recorded triangles. This makes the
one-write and two-write distance exclusions empty. It gives no
prediction of the magnitude of a turn.

Starting from the earlier coordinates, minimize squared violations
of these inequalities and the step limit with 0.001 of interior
margin on the free coordinates. The first exploratory space search
tightened the neighbour limit from two through 1.5 and 1.25 to one.
The archived certificates come from a direct search at one in both
dimensions. The search uses no later station thresholds. Round to
integer multiples of 1/200000, shifting the first coordinate to
remove any exact coincidence. Check all constraints after rounding.

| Static fit | Largest squared step | Largest squared distance sharing a corner |
|---|---:|---:|
| Plane | 39,912,961,514 | 39,868,361,296 |
| Space | 39,909,295,874 | 39,879,021,380 |

Each number is below the one-write square 40,000,000,000. For each
directed bracket of lag $k$ and integer-coordinate distance $r$,
the exact test is $r\le200000k$ and, for $k>7$,
$r>200000(k-8)$. The reader checks squares with Python integers.

## 2a · Later readings with the new positions frozen

Use [the later forecast](../transit/later.py) without changing the
clock or intervals. For every departure from 91 homes to five stations
allow the ceiling of distance through seven writes later. Score 400
departure labels each time, allowing another 100 labels for returns.
All 182,000 thresholds in each window are observed. The backward
traversal at 1279 agrees with the original 0 table hashes. Integer
flight ceilings and a separate scalar count check every score.

| Departures | Fit | Earlier assignment misses | New misses | Largest early error | Pairs missed of 455 |
|---|---|---:|---:|---:|---:|
| 901–1300 | Plane | 1,669 | 860 | 2 | 34 |
| 901–1300 | Space | 452 | 46 | 1 | 19 |
| 1401–1800 | Plane | 1,752 | 928 | 1 | 25 |
| 1401–1800 | Space | 440 | 38 | 1 | 12 |

All misses are early. The two new assignments differ on 219 of
455 forecast intervals. The [order-only control](../transit/CONTROL_PLAN.md)
with three extra labels each way still misses zero on the second
window, averaging 6.831 allowed labels against eight in either chart.
The improved space score alone does not select a dimension.

## 2b · Why the remaining errors cannot all be removed

This additional check followed the scores. Here $D_{ij}$ is a
static Euclidean distance in writes. Use only the first five
station comparisons below and the two later paths from 242.
The same argument works with 254. Each row gives an actual path
threshold, conditional on the contact and parallel ring rule.

| From | To | Constraint |
|---|---|---|
| 654 at 478 | 0 at 492 | $D_{654,0}>8$ |
| 1019 at 225 | 0 at 230 | $D_{1019,0}\le5$ |
| 654 at 206 | 572 at 214 | $D_{654,572}\le8$ |
| 654 at 159 | 1019 at 164 | $D_{654,1019}\le5$ |
| 1019 at 336 | 572 at 350 | $D_{1019,572}>8$ |
| 242 at 1286 | 572 at 1288 | $D_{242,572}\le2$ |
| 242 at 1475 | 0 at 1477 | $D_{242,0}\le2$ |

A 14-write delay with at most five writes of waiting requires
$\lceil D\rceil\ge9$, so $D>8$. Give stations $(0,654,572,1204,1019)$
weights $w=(-2,-1,1,0,2)$. Since their sum vanishes,

$$
0\ge-\left\|\sum_i w_i x_i\right\|^2
=\sum_{i<j}w_i w_j D_{ij}^2
>4(8^2)-4(5^2)-8^2-2(5^2)-2D_{0,572}^2
=42-2D_{0,572}^2.
$$

Thus $D_{0,572}>\sqrt{21}$. Yet the last two rows and the triangle
inequality give $D_{0,572}\le4$. Home 254 also reaches 572 from
906 to 908 and 0 from 1475 to 1477. The short paths are taken at
**different** departures. The contradiction needs fixed positions
across the two windows. It survives arbitrary nonnegative waiting on
the later paths and does not use the one-write neighbour condition.

This excludes retaining the first stationary calibration together
with this interpretation of later reachability. A different initial
waiting allowance, moving homes, different clocks or an independent
signal delay all remain open. No inference of expansion or gravity
follows from this failure.

## Replay

From the repository root run the archived verification. Append
`--search` for a new numerical search and JSON output. Optimizers
can return other positions.

~~~sh
python -m model.candidate_laws.unison_shuttle.beacon.refit ../runs/shuttle-L3-1020040
~~~
