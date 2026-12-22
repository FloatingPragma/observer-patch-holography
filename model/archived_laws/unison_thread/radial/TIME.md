# Which clock can time the last vacancy?

**The first active journal reference can arrive out of order.**
The broader contact order stays monotone. If one insists that
it gives the exact physical light cones, assigning one full
proper tick to every vacancy step fails in a flat inertial chart.
[Two home clocks](RADAR.md) give a separate test without assigning
the vacancy a private clock.

[Version plan](TIME_PLAN.md) · [Version reader](times.py) ·
[First accesses](times.json) · [Contact plan](ORDER_PLAN.md) ·
[Contact reader](order.py) · [Bounds](clock_bound.py) ·
[Results](clock_bound.json) · [Tests](test_times.py) · [Replay](REPLAY.md)

## 1 · A version reference and a contact transmit different information

Use every close on the [matched vacancy path](LIGHT.md).
At each active write the [journal](../../unison/versions.py)
commits its own preceding version and the preceding versions of
its three neighbours. Hence the earliest active version at
receiver $h$ with the full close at origin $x$ and label $i$
in its ancestry is $i+d(x,h)$, where $d$ counts the fewest
neighbour links. This follows by induction through the reference
sets. It dates a dependency. The observer may infer some of the
information earlier from other readings. A hash alone cannot tell
it the underlying measurement.

End each prefix immediately before the first dependency requiring
a post-stop version. Use no passive seals in place of active writes.
Compare successive access labels and the largest decrease over
any ordered pair. Each local reference interval counts
$\pi/(6\log3)$ on that clock.

| Start | Receiver | Closes | Adjacent ties | Adjacent reversals | Greatest drop |
|---|---:|---:|---:|---:|---:|
| 1503001 | 0 | 97 | 21 | 14 | 3 |
| 1503001 | 1279 | 97 | 21 | 19 | 5 |
| 1513001 | 0 | 3,619 | 921 | 459 | 7 |
| 1513001 | 1279 | 3,600 | 914 | 449 | 8 |

On 1513001 home 0 first has the reference to close 3,727 at
home 1113 in write 3,758. Close 3,730 at home 1129 is already
in its ancestry at write 3,751. The vacancy can cross several
contacts within one origin write. At a fixed address the
dependency advances by one, and with at most one neighbour hop
per write the triangle inequality precludes any reversal.

For a timelike emitter, the first unobstructed causal arrivals
on a timelike receiver must preserve order. The later emitter
event is already in the chronological future of the earlier one.
A drop $D$ requires at least $D/2$ writes of uniform timing error
to restore even nondecreasing labels. Taking the running maximum
of the labels minus $D/2$ attains this. Ordinary rounding within
one tick cannot account for any of the four largest reversals.
The actual protocol has no obligation to propagate first optical
signals by previous-version references.

## 2a · Try the aligned labels instead

Suppose the aligned labels were **reception** times $u_i$ at
inertial home 0 in flat spacetime. Take one reference tick as unit,
and supply the round face bearings $n_i$. At radius $r_i>0$, the
emission event has coordinates $(u_i-r_i,r_i n_i)$. For consecutive
closes the elapsed emitter proper time must satisfy

$$
 \tau_i^2\le 1-2(r_{i+1}-r_i)-r_i r_{i+1}|n_{i+1}-n_i|^2 .
$$

If every $\tau_i\ge1$, summing gives

$$
 1/r_N-1/r_1\ge \tfrac12\sum_i|n_{i+1}-n_i|^2 .
$$

This is 1.0520 on 1503001 and 33.5909 on 1513001. The last
radius on the longer history would have to be below 0.02978
light-writes for **any** finite starting radius. A fixed angular
control gives zero. The [reader](times.py) builds a path with
equality, starting at one arbitrary light-write and joining
successive events by straight timelike segments. This verifies
the bound without assuming uniform speed between successive
segments. Smaller clock increments add
$(\tau_i^2-1)/(2r_i r_{i+1})$ to the per-step lower bound and
can remove the forced contraction. The moving vacancy has no
private hand measurement at each close. Neither an advancing
reception clock nor a physical radius was measured here.

## 2b · Repeat using all contacts

Propagate both inputs to both outputs at the actual slots using
the [two verified deliveries](RADAR.md). Keep all earlier and later
reference labels, censoring missing ends. Both arrays are
nondecreasing on each path. A vacancy can therefore transmit an
influence through contacts before its whole previous-version
record is referenced.

Test the stronger interpretation that these contacts exhaust
causality. Use the [radar bins and finite bound](RADAR.md).
With endpoints $i,j$, $B=(1+p_j-p_i)(1+f_j-f_i)$ bounds the
squared proper time before accounting for angular change.
Since $r_i\ge r_i^-=\max(0,(f_i-p_i-2)/2)$, supplying the round
directions strengthens the bound to

$$
 \tau^2\le B-r_i^-r_j^- |n_i-n_j|^2 .
$$

| Start | Receiver | Bounded closes | Upper constant proper ticks per write without directions | Pairs with negative bound using directions | Most negative bound |
|---|---:|---:|---:|---:|---:|
| 1503001 | 0 | 106 | 0.600 | 2 | −1.85 |
| 1503001 | 1279 | 104 | 0.5774 | 70 | −22.85 |
| 1513001 | 0 | 3,628 | 0.500 | 1,239 | −46.71 |
| 1513001 | 1279 | 3,619 | 0.500 | 1,332 | −67.93 |

For home 0 on 1513001 the closes 1,255 and 1,257 both have
$(p,f)=(1245,1266)$. At most one proper unit can fit between
them in this chart. [The finite bound](Radar.lean) requires a
factor of at least four in the squared-duration inequality to
allow two equal units. With directions, closes 1,644 and 1,651
have $(1632,1657)$ and $(1636,1665)$. They give $B=45$,
$r_i^-=11.5$, $r_j^-=13.5$, chord 0.76859. The negative bound
excludes even a null connection under these calibrations.
Widening every bin by $h$ per side adds $2h$ to each factor of
$B$ and subtracts $h$ from each lower radius down to zero.
This pair alone requires $h>1.0107$ at fixed directions.
Alternatively, at fixed times each unit-vector error budget
must allow at least 0.1151 by the triangle inequality. A
constant direction removes the negative bounds on both histories.

**Control without the converse.** Keep the requirement that
recorded paths imply causality. Place the reference at the origin,
other reported addresses at radius 1/4 in the supplied directions
and local closes at their integer labels in this comparison chart.
At the reference's own address use zero radius. Every cross-address
dependency between distinct closes spans at least one time unit
and at most half a light-write in space. Linear interpolation is
timelike. This construction respects those forward dependencies
and allows extra causal pairs. It assigns the vacancy a variable
proper interval. It makes no claim about the metric at individual
slots, a measured delay or a unique physical radius.
