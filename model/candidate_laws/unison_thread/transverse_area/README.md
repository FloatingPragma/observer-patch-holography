# Two returns on one clock constrain a transverse flight

**On L3-1573002 observer 507 sees a double come back by two
routes. The six transfers take one write. A later out-and-back
through the first neighbour takes two.** At least one of those
two writes is excess over the shortest round trip in any stationary
travel metric for those stations. No angular chart or remote clock
is needed for this comparison.

The other tests below use a supplied angular calibration. They bound
a proposed rim from above, leaving its size and its response to a
source open. The records come from Unison Thread. The final repair
law remains open.

[Plan](PLAN.md) · [Signed records and seals](receipt.json) ·
[Results](results.json) · [Geometry and finite proof](GEOMETRY.md)
· [Lean](Travel.lean) · [Tests](test_read.py)

## 1 · 2a · A comparison at 507

This particular example was selected after the [planned search](PLAN.md)
for closed paths. Follow the double present at close 32. The
[full archive check](receipt.py) verifies the five intervals below
at all six homes on the circuit and at 0 and 1279. They agree on
one history. Home 507 seals at 117, 0 at 123 and 1279 at 119.
Active labels count $\pi/(6\log3)$ each on the origin clock.
No delivery interval enters the comparison.

| Write | Partners of 507 in order | Words at 507 | Traced route during the write |
|---:|---|---|---|
| 33 | 505, 506, 504 | 68, 40, 52 | 507 → 505 → 458 → 459 → 456 → 504 → 507 |
| 34 | 504, 506, 505 | 70, 70, 70 | Held at 507 |
| 35 | 505, 504, 506 | 70, 70, 70 | Held at 507 |
| 36 | 505, 504, 506 | 68, 40, 40 | 507 → 505 |
| 37 | 506, 504, 505 | 40, 40, 52 | 505 → 507 |

In base three the four digits are the two entering loads and the
two leaving loads, local side first. Word 68 sends the double, 52
receives it, 70 retains it against a single and 40 compares two
singles. The other homes' words show that every intermediate
contact preserves the trace without encountering another deviation.
The active sign of a transported clock hand is a different reading.
There is no claim here that the hand or a stable particle follows
the double.

Let $a,b$ be the shortest directed travel times between 507 and
505, in the two directions, measured in units of one 507 write.
Assume stationary stations and travel times on these two trips
and that the traced passages visit the indicated stations in order.
On the first trip 507 reaches 505 and gets back via a detour. Thus
$a+b\le1$. The second interval is 2, so its excess over $a+b$ is at
least 1. This includes any time between a close and actual departure
or between arrival and a close. With an error of at most $\delta$
per 507 write the lower bound is $1-3\delta$.
[one_clock](Travel.lean) proves the inequality. The comparison
allows different forward and reverse times. Even a causal curve
can wait, change speed or take an indirect route.

If we add the angular and optical hypotheses below, the first
circuit costs at least $0.546141\,w$, with $w$ the areal radius
in light-writes. Two shortest flights on the second cost at most
$0.184144\,w$. Their excess in the recorded interval is therefore
at least **1.662826 writes**, or **1.653034** with the allowances
below. This example is in the shortest history, whose
[electrical contrast](../compass/LATE.md) was inconclusive.
The launches at 32 and 35 belong to the low and middle selections.
This is a timing control.

## 2b · How many other paths constrain a shell?

Read the [two verified deliveries](../ranging/view/hashes.json)
from each of three ordinary L3 starts. There are no extra trials.
[Check every measured split](../ranging/packet.py) including all
the contacts without transfer. At every close from 22 through the
penultimate active close start at each non-single home. Follow its
deviation through the next write. Stop at a cancellation or an
encounter with a like deviation. Require at least one transfer and
an uninterrupted trace through the ending close. [Reverse each
trace](paths.py) independently from the ending words. Exclude
paths touching 0 or 1279 so either receiver can separately ask if
the remaining stations could occupy one shell around it.

| L3 start | Launches | Wait | Like | Cancel | Visits 0 or 1279 | Kept | Closed in one write |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1573001 | 7,166 | 855 | 180 | 48 | 46 | 6,037 | 4 |
| 1573002 | 2,570 | 277 | 383 | 18 | 9 | 1,883 | 1 |
| 1573003 | 7,728 | 946 | 208 | 56 | 26 | 6,492 | 7 |

For each accepted trace from $i$ to $j$, require that its
transverse travel cost fit between close $t$ at $i$ and close
$t+1$ at $j$. Test a common stationary shell, one proper unit
per write at the stations and **arbitrary constant clock offsets**.
The directions are the normalized rows of the
[three dipole modes](../compass/diamond.py), a supplied interpretation
of the measured graph. No actual angular bearing or common range has
been established. A home is a station only under this hypothesis.

Add the constraints around directed cycles. Offsets then cancel.
A cycle can join paths from different dates and different signs
of load. Only a continuous trace such as the one at 507 is called
a single trip. The [finite calculation](GEOMETRY.md) gives
upper limits on $w$ in units of the distance light travels in one
shell write. For the chord tests the angular radius in the static
optical metric has slope at most one in magnitude in the region
probed. This permits shortcuts through the interior.

* **Ends** charges only the chord between the first and last homes.
* **Stops** charges chords via every transfer home.
* **Shell** requires motion confined to the surface through every stop.
* **Excess** is a lower bound in writes on the excess over shortest
  flights via those stops on at least one reading, using the Stops
  bound. The final column allows 0.001 rad of error per angle and
  0.001 write per clock increment.

| L3 start | Group | Paths | Ends | Stops | Shell | Excess | With errors |
|---|---|---:|---:|---:|---:|---:|---:|
| 1573001 | All | 6,037 | 3.576636 | 1.810984 | 1.810348 | 0.888814 | 0.884648 |
| | Low | 3,125 | 3.777834 | 1.810984 | 1.810348 | 0.888814 | 0.884648 |
| | High | 863 | 4.256678 | 3.567161 | 3.566105 | 0.780994 | 0.758506 |
| 1573002 | All | 1,883 | 4.172300 | 1.831029 | 1.830396 | 0.887583 | 0.883368 |
| | Low | 530 | 5.205469 | 1.831029 | 1.830396 | 0.867277 | 0.862816 |
| | High | 471 | 6.315404 | 5.457205 | 5.455300 | 0.604434 | 0.593146 |
| 1573003 | All | 6,492 | 3.470870 | 1.810984 | 1.810348 | 0.888814 | 0.884648 |
| | Low | 4,542 | 3.470870 | 1.810984 | 1.810348 | 0.888814 | 0.884648 |
| | High | 590 | 4.107721 | 2.746665 | 2.745707 | 0.831368 | 0.825544 |

The low and high groups use the same [predicted dipole quartiles
at the launch close](../compass/LATE_PLAN.md) as the next-opening
meter comparison. The original meter statistic uses **every**
label in its group. Many labels contribute no route and others
contribute several. The limits compare a putative common shell per
group. The unequal bounds cannot establish a radius change or even
its sign. A common sufficiently small radius fits the one-sided
costs with zero offsets. A purely electrical surface explanation
also remains. Measured offers and the appointment rule
[account for the load motion](../ranging/README.md).

## Replay

Use the [Thread environment](../REPLAY.md) at the repository root.

~~~sh
set -e
p=model.candidate_laws.unison_thread.transverse_area
d=model/candidate_laws/unison_thread/transverse_area
python -m "$p.read" | cmp - "$d/results.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Travel.lean")
~~~

To verify all eight separate deliveries on the [original full
archive](../compass/REPLAY.md), use the existing settlement files.

~~~sh
python -m "$p.receipt" ../runs/thread-compass-157 | cmp - "$d/receipt.json"
~~~

[Inputs and original manifest hash](../ranging/view/hashes.json)
· [Forward and reverse extraction](paths.py)
· [Cycle certificates](cycles.py) · [Intervals](read.py)
