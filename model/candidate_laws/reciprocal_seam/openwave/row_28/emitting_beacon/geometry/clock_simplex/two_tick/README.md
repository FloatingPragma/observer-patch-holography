# Run the two-tick test on the named Level 1 arm

**The stock arrived, but the second-tick bit followed the hand's
booking.** It did not select either geometry. The field control
also found an exact obstruction on the original wiring. These
are outcomes on the finite named arm, not a claim that the model
cannot admit a shared geometry.

## What was actually compared

Observers 0 and 4 both reconstruct the same start at `(8,2)`
and stop at `(1,6)` on the active electric release
`20261203-electric-seams-v1`. The notation identifies the owner
and local record, not a universal time. The unique native
custody path is

```text
(8,2) → (4,3) → (0,4) → (3,5) → (1,6)
```

Every transfer copies origin 10's report with load 2. There is
no direct enrolled contact from 8 to 1. Holding a commissioned
copy at observer 4 for one local update retains all four
crossings but moves earliest receipt to `(1,7)`. None of the
five archived terminal rows has a completed hand reading.
[Native custody, reversal and wait controls](custody.md)

On replicas, use the exact gateway mouths in that itinerary.
Start a neutral orbital hand at owner 8 and transfer its three
amplitudes over the actual internal exchanges and four
inter-observer gateways. Check complete transport with the
complex one-stock Hamiltonians and an independent permutation
reduction of the full swaps. On arrival at owner 1, read two
clock gaps in quadrature on separate copies. The local stationary
controls correctly resolve 1.5 and 2.5 **booked exposure units**
on either side of the bit threshold. Each analyzer uses
1,048,576 simulated trials. Unoccupied and shuttered controls
produce no stock at the arrival analyzer and no time reading.

| Commissioned arm on the same booked route | Decoded orbital phase as exposure | Second booked tick |
| --- | ---: | --- |
| Transfer with no extra hold | 0 to 0.002947 | No |
| Additional service at observer 4, hand parked | 0 to 0.003913 | No |
| Same additional service, hand enabled | 2.494829 to 2.503406 | Yes |

Both wait arms retain the same carrier through the same route.
The phase bit changes when the hand is enabled locally during
the wait. The tag control independently places the delayed
report at a different record. The orbital read is at the end
of the commissioned replica itinerary. Neither comparison treats
a real added physical wait as a time-invariant worldline or
assigns one Planck time to each programmed pulse. The agreed
Planck clock dates the home reports, not this orbital phase channel.
[Counts and transport controls](carried-relay.json)

## Why a second signal does not date the proper arrival

In the same archive, a signed winding at 8 propagates on a
17-face electric component. It has exactly zero signed contrast
at all three enrolled seams of observer 1, for any passive
update count. Opening one specified missing seam changes the
instrument and gives opposite-sign readings at 1 on field
appointment 2. The detector resolves the changed circuit, but
appointment 2 is not a second proper tick at the old endpoint.
[Independent passive field replay and positive control](FIELD.md)

## The geometry test we can now specify more sharply

For the original **straight** path the frozen charts still
predict 2.563 and 1.869 Planck times. But even if the recorded
relay route were timed with an ideal proper clock on geodesic
segments through its same five milestones, its summed proper
times would be only **1.504** and **0.820** Planck times.
Both describe a second-tick **no** on that broken path. So
a negative result on a relay is not the negative result of
the original free-path test.

There is a shorter alternative if a proper carrying hand can
be qualified on the recorded legs. Ask if its **first** tick
occurs before the stop. The tested planar chart predicts no
even if each path segment contributes its maximum proper duration
between the same marks. The rank-three chart predicts yes for its
piecewise geodesic path, and still does if an independent
comparison bounds the total path deficit by 3/8 Planck time
and the clock error by 1/8. For a decisive no, that path bound
matters. This is a prediction, not a measured proper tick.
[Broken-path forecast](relay-metric.json) · [Proper time and path-deficit theorem](protocol.md)

To qualify the needed hand, use matched control paths with the
same programmed exposure but different independently surveyed
proper durations. Checking a booked hold alone does not suffice.
No higher sphere level is needed for this qualification.

The [executed first-tick follow-up](../first_tick/README.md) carries a
running hand on the same four gates. It still reads the booked exposure.
The separate equal-exposure timing control has opposite first-proper-tick
outcomes. The hand does not yet qualify for the held chart comparison.

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.geometry.clock_simplex.two_tick
python3 -B -O -W error -m "$p.custody" --verify
python3 -B -O -W error -m "$p.field_arm" --verify
OPENBLAS_NUM_THREADS=1 python3 -B -O -W error -m "$p.carried" --verify
python3 -B -O -W error -m "$p.relay_metric" --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/emitting_beacon/geometry/clock_simplex/two_tick/protocol.lean)
```
