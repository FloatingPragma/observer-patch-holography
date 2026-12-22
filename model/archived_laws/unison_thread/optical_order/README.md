# Can the order of contacts time two trips?

**All three histories contradict fixed directed travel times
if first opportunities locate light arrivals to one local
clock bin.** Each home may convert its clock by any strictly
increasing function. One extra label on each side of every bin
removes the contradictions in this test. Communication delays
remain a possible explanation. The test measures no gravity.

[Plan](PLAN.md) · [Results](results.json) · [Proofs](Commute.lean)
· [Why optical timing leaves area open](AREA.md)

## 1 · What the stations have

Homes 0 and 1279 compare the full [Thread settlements](../compass/README.md)
at their own seals. Each active write counts $\pi/(6\log 3)$
on its origin's reference clock. Use the stations 0, 1279 and
639. The third is the lower midpoint of the address numbers.
An address supplies no measured direction or distance.

Use the [contact interpretation](../radial/RADAR.md). Each of
three ordered contacts per active write allows both outputs
to access both inputs, including a contact without transfer.
For source close $i$ at X, let $f_{XY}(i)$ be the first close
on Y that descends from it. Its absence through active stop is
censoring. Stop delivery and seals supply no further contacts.
This table identifies opportunities to convey information.
No observer sent an identified challenge or detected an optical
arrival in this comparison.

The [two sweeps](collect.py) agree on all six directed tables.
For 0, propagate the earliest reachable target labels backwards
through disjoint contacts. For 1279, propagate the latest source
labels forwards through mutually exposed local slots, then
invert each list. Both receivers check the settlement digests,
journal commitments, appointments and seals. Their copies
count once. [Extracts and hashes](view/hashes.json)

## 2a · A timing prediction that needs no clock fit

Let $u_X(i)$ be any strictly increasing reading of each station's
local clock on a common optical time scale. The hypothesis
under test gives each directed path its own constant delay
$d_{XY}$. The two directions can have different delays.
The extra hypothesis of faithful bins gives, with $f=f_{XY}(i)$,

$$
 u_Y(f-1) < u_X(i)+d_{XY} \le u_Y(f).
$$

This includes the optical travel times of fixed stations in a
stationary geometry with curved spatial sections, or any positive
conformal rescaling of that geometry. For example, in
$-dt^2+a(t)^2 h$ with any positive scale factor and fixed spatial
metric $h$, fixed comoving stations have constant optical travel
times in $\int dt/a(t)$. A static lens or fixed delays in these
units are allowed. No common rate, epoch or global physical
clock follows from the records.

Choose anchor A. Compare ABACA with ACABA starting at the same
A label. Along the first path take $f-1$ after each leg. Along
the second take $f$. Adding the inequalities cancels intermediate
readings. The two sums of delays are identical, so the lower
chain must end at a **strictly earlier label** than the upper
chain. Interchanging the paths gives a second comparison.
These are algebraic bounds drawn from different launches. They
do not describe a signal leaving before it arrives.

Here are positive gaps, which contradict even the weak version
with both endpoints included. Each row gives the anchor's two
intermediate stations in the order used for the lower chain.
The upper chain takes them in reverse order.

| L3 start | Anchor | Lower visits | Lower labels | Upper labels | Gap |
|---|---:|---|---|---|---:|
| 1573001 | 639 | 1279 then 0 | 43, 48, 52, 61, 68 | 43, 52, 59, 63, 66 | 2 |
| 1573002 | 1279 | 0 then 639 | 38, 48, 57, 61, 64 | 38, 42, 46, 55, 63 | 1 |
| 1573003 | 1279 | 0 then 639 | 78, 87, 98, 103, 107 | 78, 82, 86, 95, 106 | 1 |

For example on 1573002 the first opportunity at 0 from 1279
close 38 is 49. Omitting the strict lower side would let any
sufficiently small travel time pass that one comparison.

If each directed delay varies with launch, the same sum gives

$$
 \sum_e (d_e^{\rm lower}-d_e^{\rm upper})
 > u_A(i_{\rm lower})-u_A(i_{\rm upper}).
$$

A gap of $g$ labels therefore requires a change greater than
$gm/4$ in at least one of these four delays if each anchor
increment across the gap is at least $m$ in optical units.
A universal numerical $m$ requires calibration. The
[Lean check](Commute.lean) proves these inequalities given
the respective leg bounds.

## 2b · How sensitive is this exclusion?

The [reader](read.py) discards a launch unless all four chains
are complete. It checks each anchor separately. Counts below
give contradicting launches over complete launches at the
original resolution. Overlapping windows share readings.

| L3 start | Active writes | Anchor 0 | Anchor 1279 | Anchor 639 |
|---|---:|---:|---:|---:|
| 1573001 | 622 | 2 / 585 | 4 / 592 | 7 / 594 |
| 1573002 | 75 | 2 / 40 | 3 / 47 | 1 / 47 |
| 1573003 | 1,400 | 1 / 1,362 | 3 / 1,371 | 5 / 1,375 |

At home 0 all contradictions occur at launches from 22 onwards.
On the short and long histories the home 0 witnesses use
strict lower endpoints. A separate comparison ranks ABA and
ACA without composing them. No station sees a decisive reversal
of this ranking in any of the histories.

Repeat with $f-1-k$ and $f+k$ for $k=1,2$ at every leg. No
four-leg contradiction remains. This is a necessary test.
It gives no joint fit at those tolerances. [Results](results.json)
list each cyclic choice of A, B, C in order 0, 1279, 639.
Each count triple gives complete launches, cases with the
first path's lower bound at or above the second path's upper
bound, and the reverse. For single returns the second and
third counts indicate rankings. A contradiction would need
both. The late counts start at label 22. Witnesses maximize
the gap, choosing the earliest launch in a tie.

On constructed nonlinear clocks with rounded arrivals and six
unequal fixed delays the reader finds no contradiction. Adding
half the optical launch time, rounded down, to the delay from
0 to 1279 gives 86 contradictions on 86 complete launches at
0 and reverses the single-return ranking. These are detector
controls only.

A moving station, a signal that waits for service or an evolving
optical geometry can violate the joint premise. The next physical
comparison needs tagged signals, receptions, known waits and
emissions on the stations' own clocks. Even perfect timing
leaves [proper area at fixed volume](AREA.md) open.

## Replay

Use the [Compass replay](../compass/REPLAY.md) from the repository
root to make the full runs at `$work/full`. Then run

~~~sh
d=model/candidate_laws/unison_thread/optical_order
p=model.candidate_laws.unison_thread.optical_order
python -m "$p.collect" "$work/full" "$work/optical"
diff -qr "$work/optical" "$d/view"
python -m "$p.read" > "$work/optical.json"
cmp "$work/optical.json" "$d/results.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Commute.lean")
~~~

The reader and [tests](test_optical_order.py) also run from
the compact tables. Tests check the first 22 delivered labels
independently and compare a scalar walk against every count and
witness. Only the full replay checks the later contact tables
against complete settled journals.
