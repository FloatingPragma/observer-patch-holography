# Which previous records account for the fourth reading?

**2a · Observer 105.** In 88 matched comparisons on Thread L2-1552002,
105 receives exactly the same earlier versions at write 4 and records
different loop readings at that write. The earlier changed report nearest
105 enters its version at 5. The perturbed opening itself enters at 9.
The record of a round trip of a previous version is available at 17.

This is a retrospective test on the [408](../seat_stress/CROSS_PLAN.md)
and [436](../seat_stress/VOLUME_PLAN.md) preparations. Eight original
settlements and 96 variants share draws. At fixed write-3 mask, scale
only one first raw offer difference by 1+d. Retain both signs of
1/4, 1/32 and 1/256 in the [results](influence.json). The earlier
[admission test](../seat_stress/cross.py) excludes the eight +1/4
variants at 408. The 40 and 48 eligible pairs reuse the eight originals.

## 2b · What a version imports

[Every active commit](../../unison/versions.py) takes its own previous
version and the previous versions of its three neighbours. An earlier
payload written at home s on label t first belongs to home h's version
at label t + d(s,h), with d the number of neighbour steps. Every import
uses at least one label per step and a shortest path attains this bound.
The shared initial records agree. For each t = 1,2,3 compare **all**
direct fields of every home, including both offers, every local word,
order, sign, consent, closing and incident loop reading, byte for byte.
Compute the nearest distance to a changed payload. The minimum of t
plus these distances determines whether any differing earlier record
has reached h on 4. Rebuilding all four preceding version commitments
gives the same verdict in every case.

| Edge | Home | Nearest changed homes on 1,2,3 | Distances | First import from 1–3 | Source on 1 | Nested copy | Earlier versions equal on 4 | Loop changed on 4 |
|---|---:|---|---|---:|---:|---:|---:|---:|
| 408 | 105 | 7,102,111 | 6,4,2 | 5 | 9 | 17 | 40/40 | 40/40 |
| 408 | 107 | 4,103,109 | 6,4,2 | 5 | 9 | 17 | 40/40 | 40/40 |
| 408 | 110 | 7,102,111 | 5,3,1 | 4 | 8 | 15 | 0/40 | 40/40 |
| 408 | 242 | 7,102,111 | 7,5,3 | 6 | 10 | 19 | 40/40 | 0/40 |
| 436 | 105 | 90,253,254 | 6,4,2 | 5 | 9 | 17 | 48/48 | 48/48 |
| 436 | 107 | 90,253,254 | 7,5,3 | 6 | 10 | 19 | 48/48 | 0/48 |
| 436 | 110 | 93,250,249 | 6,4,2 | 5 | 8 | 15 | 48/48 | 48/48 |
| 436 | 242 | 90,253,254 | 5,3,1 | 4 | 8 | 15 | 0/48 | 48/48 |

For 105, the first such imports travel from 111 through 110 or from
254 through 242. The source is the nearer endpoint of 408 (73,75) or
436 (94,95). A version of that endpoint first contains 105's own
write 1 at label 9. Its first copy back at 105 takes eight more active
writes. Both arms are still active. These 16 intervals on 105's clock
are the cost of nested copying. This calculation supplies no
source reaction, light calibration or physical distance.

**Full version status.** The *new* version on 4 includes the loop
reading itself and therefore differs wherever the last column shows
a change. Equality in the penultimate column covers the complete
strict version past. For the two quiet controls, matching loops and
offers cannot certify equality of the full fourth version from the
compact extracts. They omit some other fourth-write fields.

## Could the sequential contacts carry it?

All 88 eligible pairs have identical local opening offers on 4 at
all four homes, identical sphere-wide winner comparisons and identical
partner orders through 4. Derive order 4 by the [actual priority
rule](../../unison_shuttle/law.py) from closing 3 and the last recorded
loads. The tests independently sort at each endpoint and check order
4 against the eight [original histories](../seat_joint/view/).
Identical incoming loads, appointments and winners force identical
new load words by induction over the contacts, including within each
pass.

Give a more permissive relay every opportunity. At each appointment
allow **any** prior information held by either home to reach both.
Carry it forward on each home. Release the change at both ends before
all first appointments, at the source meeting, or at first close.
Count possible paths to each home by close 4. This uses local orders
only. Forward propagation and a reverse search agree in both arms.

| Edge | Home | Opening | Meeting | Close |
|---|---:|---:|---:|---:|
| 408 | 105,107,110 each | 40/40 | 40/40 | 40/40 |
| 408 | 242 | 10/40 | 10/40 | 10/40 |
| 436 | 105,110 each | 48/48 | 18/48 | 18/48 |
| 436 | 107 | 18/48 | 0/48 | 0/48 |
| 436 | 242 | 48/48 | 24/48 | 24/48 |

At 105 all successes first reach close 4. For 436 only masks 3,5,7
admit a relay from the meeting or first close. The other 30 pairs
still change the loop reading. Early disclosure removes this timing
obstruction. A path establishes an opportunity only. Thread draws
offers before the appointments and also updates the loop field.
Neither version imports nor arbitrary appointment relays exhaust
the dependencies of that circuit.

At 105 exactly one incident loop changes, 151 for 408 and 30 for
436. The smallest Euclidean shifts over the recorded channels are
7.0262e−7 and 6.4853e−6 respectively. A deterministic prediction
using just the strict version past, even with the local fourth offers
and load words, must err by at least half the paired shift on one
arm by the triangle inequality. The preparations share detector noise.
This measures controlled dependence. It gives no one-shot sensitivity
with fresh noise, excludes no stochastic prediction on that basis,
and establishes neither a relativistic speed nor gravity.

[Reader](influence.py) · [independent checks](test_influence.py).
These use sealed compact extracts. The [408](../seat_stress/test_cross.py)
and [436](../seat_stress/test_volume.py) replay tests check those
extracts against full settlements. Run from the repository root.

```sh
python -m model.candidate_laws.unison_thread.seat_diamond.influence
python -m pytest model/candidate_laws/unison_thread/seat_diamond/test_influence.py
```
