# Can a free signed field identify the held clock's arrival?

**Not on the archived Level 1 face wiring.** Observer 8's enrolled
face and observer 1's only enrolled face belong to disjoint
edge-connected components of the passive field update. The
book contains the named ordered events `(8, 2)` and `(1, 6)`, but
a closed-loop field launch at 8 gives no matching arrival at
any of observer 1's three enrolled seams. A single rebooking
restores a response as a sensitivity control. Neither the null nor
the rebooking dates the named arrival on a freely carried clock.
[Full replay and receipts](field_arm.py) · [Signed contrasts and archive hashes](field-arm.json)

Verify the active Level 1 release
`20261203-electric-seams-v1`, the manifest, all four complete
material tables, the two-sided enrollments and the opposite
archive signs. The only fully enrolled face incident to 8
is `(8, 11, 9, 6, 7, 4)`. Its closed-face component contains
17 faces. Observer 1 reads the enrolled seams to 3, 18 and 25.
It has one closed face, `(1, 25, 66, 28, 18)`, which shares
no side with any other active face. The seam to 3 is not on
any closed face in the archived preparation. Other enrolled
links can carry first reports without a closed face.

Use a fresh charge-balanced preparation on this wiring, not an
assumption about absolute fields from primary archive changes.
Three parked reference charges balance the movable charge at 8.
Apply exact material swaps to make a closed winding and return all
stock to its starting slot. Compare positive winding, reversed
winding and no winding on otherwise matched copies. After release,
run just the fixed-chart, source-free curl on every active face.
The source monitor at seam 4–7 reads a signed difference. The
archive-wiring difference is exactly zero at all three receiver
seams in all 17 sampled appointments. An independent incidence
recurrence agrees on all the measured contrasts.

The null is not due to detector sensitivity or a short run. For
the difference between wound and unwound preparations, the initial
field is supported on the source face's sides, with zero magnetic
difference. The edge-to-face update can enlarge that support only
by a face that touches one of those sides. All such faces lie in
the same active edge-connected component. The reverse face-to-edge
update likewise cannot leave its sides. Induction preserves the
block at every appointment. This does not rule out a different
instrument or a different channel between the same observers.

Checking all 15 missing sides finds three possible *single*-edge
rebookings that connect a face at 1 to the source chart. Adding
2–3 gives the shortest face path, with two steps. On that
rebooked replica, retain the same starting stocks and add zero
field on the new side. The first differences at observer 1
are **+1/27** on 1→3 and **−1/27** on 1→25 at field appointment
**2**, in units of one-third of the elementary charge. Reversing
the winding reverses those signs. Holding free curl off makes the receiver difference
zero even on this positive-control wiring.

The positive-control timestamp counts field updates in a changed
apparatus. It is not the held clock's second proper tick and is
not synchronized to either journal label. A null receiver does not
supply a “no” to the proposed physical two-tick test. It identifies
why this passive detector cannot supply that comparison on the
archived preparation.

```sh
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.geometry.clock_simplex.two_tick.field_arm --verify
```
