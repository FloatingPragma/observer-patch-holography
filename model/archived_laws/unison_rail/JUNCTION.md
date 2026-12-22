# Is a crossing free motion in a fixed frame?

**No for these four trips on Unison Rail.** At home 272
a single negative charge uses all three pairs of ports
on three successive visits. Whatever fixed bearings are
assigned to the three contacts, at least one visit needs
an impulse above 7.638 in the model's momentum units.
The clock and [weight readings](README.md) survive this
test. Their interpretation as free flight through the
home fails. The final law remains open.

## 1 · Substrate

Use the [same releases](manifests.json), without a new
drive. A charge reaching a home keeps its energy and
longitudinal momentum magnitude as it takes the new
exit. Turning the row convention around changes the
sign of the difference. The two electrical kicks on
either side are separate. No momentum vector for the
junction enters the [rule](../unison_aperture/law.py).

## 2a · Observer measurements and effective quantum fields

Use [four marks from one home](junction.py) at the
local echo spacing. Require three consecutive crossings,
one arrival from each contact. Follow the [same isolation
conditions](../unison_aperture/MEASURE.md) at the common
home. At each visit two contacts report one piece each,
with durations adding to one within rounding. The third
is idle. Each magnitude and duration must reach 0.0001.
No new conversion may occur on the two contacts.
Each intervening mark has a single interior occupant
on the outgoing contact, which supplies the next arrival.
All three signs must agree. These checks link one
carrier across all three visits without a simulator
identifier.

Orient each contact away from the home. For a piece
of duration t, transfer x and voltages G,H write

    v = x/t,     I = q t (G+H)/2,     W = (G²−H²)/2.

Add W to the measured energy before arrival and
subtract the outgoing W from the final energy. Take
their common interval for the junction energy U.
The [work rule](THEORY.md) gives the signed momentum
at the end of the arriving piece as vU+I(1−v²)/2,
and at the start of the departing piece as vU−I(1−v²)/2,
using the corresponding readings. Negate the incoming
value to compare magnitudes. Independently use the
pilot to orient the earlier beam difference and add
its impulse, then compare with the final difference
less the outgoing impulse. Use the common positive
interval p of all four determinations. Each real
reading allows 0.5001 millionths.

On Level 2 seed 99193 with the Spindle hand, home
272 follows the negative charge from mark 1268.

| Local ending mark | Arriving from | Leaving toward | Momentum at the home |
| ---: | ---: | ---: | --- |
| 1269 | 200 | 275 | 7.751662 to 7.751664 |
| 1270 | 275 | 136 | 7.882878 to 7.882880 |
| 1271 | 136 | 200 | 7.316627 to 7.316629 |

The charge reverses on the two intervening contacts.
The following bound concerns the three turns **at the
home**. It excludes the separate reflections en route.

## 2b · Emergent consensus universe

Suppose each contact has a unit outward bearing at
a point junction. Use a common local rest frame at
each encounter and require the three mutual angles
to stay fixed across the visits. A common rotation
of the frame is immaterial. Suppose the momentum
determined above points along the contact with
opposite directions for approach and departure.

For a passage from contact a to b, the change in
momentum is p times the sum of their outward unit
vectors. With u, v and w the three bearings, the
squared changes divided by the respective p² sum to

    ‖u+v‖² + ‖v+w‖² + ‖w+u‖² = 3 + ‖u+v+w‖² ≥ 3.

Thus the largest impulse is at least √(3 / Σ 1/p²).
Use the lower endpoints with outward rounding. This
argument applies in every positive spatial dimension
with a Euclidean tangent metric. Equivalently, two
unforced passages through distinct pairs would make
two bearings identical and the third opposite. The
remaining turn would then be a complete reversal.
Three equal momenta and bearings spaced by 120 degrees
in a plane attain the squared bound.

Homes 0 and 319 each recover these four trips from
the Level 2 reports. A run with no qualifying trip
supplies no bound. Each row concerns a different
local trajectory.

| Hand | Seed | Home | Sign | Lower bound on largest impulse |
| --- | ---: | ---: | ---: | ---: |
| Spindle | 99193 | 66 | + | 10.913 |
| Spindle | 99193 | 272 | − | 7.638 |
| Loom | 100193 | 224 | + | 1.057 |
| Loom | 100193 | 232 | − | 3.338 |

A fixed guide can scatter the charge. But a free,
initially stationary body of finite invariant weight
R cannot absorb a nonzero impulse J at unchanged
weight without gaining energy √(R²+J²)−R. The Rail
charge loses no energy at the instantaneous turn.
A recoil model must specify another energy source,
a moving scatterer, a change of internal energy or a
different crossing rule. Other possibilities include
moving relative bearings or an extended receiving
region. The argument does not exclude curvature or
measure an attractive force.

### Can an already moving body take the recoil?

Allow any incident momentum Q of a finite body at
a turn. Suppose only the charge and that body exchange
momentum at the turn. Use a single inertial frame with
fixed bearings through the return. Write d for the sum
of the two outward bearings. On the way back through
the same two contacts the charge again gains momentum
along d. The order of the contacts makes no difference.

If the body has the same energy and invariant weight
just before and after each hit, the first hit gives

    ‖Q−p d‖² = ‖Q‖²,     Q·d = p ‖d‖²/2.

Let K be the net impulse the same body receives
**between** hits. The second hit with magnitude r
then requires

    (Q−p d+K)·d = r ‖d‖²/2,
    K·d = (p+r) ‖d‖²/2.

So ‖K‖ ≥ (p+r) ‖d‖/2. With no intervening impulse,
only opposite bearings work. The three pairs cannot
all be opposite. This argument allows different Q
and different charges for each return experiment.
It needs unchanged mutual angles across experiments.

Take the first two consecutive resolved passages in
reverse order through each pair, with no skipped
span. Require the same sign within a return. Apply
the three-bearing bound above to the three means
(p+r)/2. At Level 2 seed 99193 all three returns
occur at 16 homes with the Spindle hand and 10
with Loom. No other release has a complete set.
For instance home 23 with the Spindle hand sees
negative charge on each of the six visits.

| Out and back via | Local marks | Lower bound on mean momentum |
| --- | --- | ---: |
| 21 to 22 to 21 | 1257, 1259 | 2.024008 |
| 21 to 20 to 21 | 1323, 1325 | 3.739727 |
| 20 to 22 to 20 | 1465, 1467 | 6.419449 |

At least one return requires an intervening impulse
above **2.970**. A moving body in isolation fails
too. A guide coupled to other parts of the apparatus
can still work. These are lower bounds under the
fixed bearing and recoil hypotheses. The meters
have yet to detect a reaction body.

The [tests](test_junction.py) include a case attaining
the normalized bound and an inconsistent pilot. A
separate test reverses the common sign of each negative
signal and its probes after each service. Reordering
storage also preserves the physical service priorities
and ties. The sealed pilot records stay identical.
This is a test of what the meters cannot read. Changing
storage order is no physical exchange experiment.

After the [Rail replay](README.md#replay) use

```sh
python -B -W error -m model.candidate_laws.unison_rail.junction "$output"
```

Each panel gets `junctions.json`. The Level 1 pilot
has no such trip.
