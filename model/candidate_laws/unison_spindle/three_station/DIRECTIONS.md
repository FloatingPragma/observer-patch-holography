# What does the third side of a triangle tell the observer?

**All three stations recover the other two complete active
packets after four delivery writes.** Home 494 sees both at
320. Each last active packet dates from 316 at its origin.
All three can compare both directions of each pair. The
[active return](README.md) took at most three writes on 494's
clock. Calling each four-write lag a light distance in one
stationary geometry fails immediately.

[Order of choices](DIRECTIONS_PLAN.md) · [Reader](directions.py)
· [Seals and receipts](inboxes.json) · [All predictions](directions.json)
· [Independent checks](test_predictions.py)

## 1 · What the clocks record

Use the [original settlements](REPLAY.md). Reopen each station's
delivery on the highest-ranked route in each history. Verify its
own seal and the shared active digest. Recover the arrival of
each other origin from the committed delivery rule. Compare with
a second calculation of the minimal number of neighbour relays.
The delay of a complete packet measures that protocol.

For a proposed static assignment assume one common period in
the active and delivery stages, with unknown constant offsets.
The mean of the two reciprocal delays cancels those offsets.
If direct transport at speed $v$ with no processing delay
explains both directions, each of the three lengths would be
$4v$ in light-write units. To allow for a half period at both
emission and reception, also consider lengths in $[3v,5v]$.
A causal traversal of the three legs in at most three periods
requires $v\le1/4$ at the central values or $v\le1/3$ with
that tolerance. Waiting in delivery or changes in the distances
between the active and final comparisons invalidate that translation.

## 2a · Predict the third side

Use the [supplied face centres](../../../archived_laws/unison/round_screen/geometry.py)
$n_i$ on the unit sphere. In a locally Euclidean assignment observer
$i$ knows the reciprocal delay to each other station. Put the
origin at $i$, use those delays as radial distances in packet
units and forecast every separation between two other stations.
Compare three choices of direction to station $j$.

* Use $n_j$ directly. On 494, 506 and 500 every two target
  directions have chord less than 0.48, even allowing each
  its entire triangle. All cross-corner dots exceed
  $1-0.48^2/2>0$ and normalized convex combinations preserve
  this lower bound. With both radii in $[3,5]$, squared
  separation is at most $4+15(0.48)^2<9$. Indeed the maximum
  is at a corner of the radius rectangle. This misses the
  third side even with tolerance.
* Use $(n_j-n_i)/|n_j-n_i|$. In order of receivers 494, 506,
  500 the predictions are 4.193, 3.911 and 3.894 against 4.
* Project the difference into the receiver's tangent plane
  and normalize. The predictions are 4.242, 3.960 and 3.942.

## 2b · Does this extend to the other stations?

The table counts predictions missing the measured reciprocal
lag by more than one write. Each pair can enter from multiple
viewpoints. The observations overlap. All predictions use the
same layout that determines the relay graph.

| Loop | Receiver comparisons | Raw direction | Relative direction | Tangent plane |
|---|---:|---:|---:|---:|
| L3-1804 | 660 | 378 | 3 | 3 |
| L3-2804 | 1,365 | 716 | 42 | 40 |
| L3-3804 | 2,448 | 1,428 | 58 | 59 |
| L3-41004 | 495 | 234 | 6 | 6 |

For 494 alone the relative directions predict all 55 other
pairs within 0.930 writes. Several other viewpoints fail.
A separate joint model fixes a single scale by the first
494–506 comparison, giving 13.1291 packet periods per unit
chord. On L3-1804 all 66 pairs fit to one write. On the three
other loops it misses 24 of 105, 2 of 153 and 8 of 55.
Projection into the tangent plane at launch misses 24, 4 and 8
on those loops. The raw comparisons favour a receiver-relative
bearing. They do not select a third spatial dimension. No
calibration turns these packet times into gravitational distances.
