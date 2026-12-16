# Can the P receiver emit a sharp current?

**2a · Yes, on a fresh booked trial.** Orient the [P receiver](../row_27/rail_match.md)
from X to Y. Their settled charges predict an outward change of −3
at X and +3 at Y in thirds of the electric unit. Both primary changes
were zero. Neither observer had an archived idle booking.

[Extract and predictions](tap_stock.json) · [Reader](tap_stock.py) · [Checks](test_tap_stock.py)

| Home | Key | Settled load | Charge in thirds |
|---|---:|---:|---:|
| G | 1597177767 | 0 | 0 |
| X | 1597177765 | 0 | 0 |
| Y | 1597177786 | 1 | −3 |
| K | 1597177787 | 1 | +1 |

Both Level 202 cuts r3000 and r13952 give these same records on
`20261203-electric-seams-v1`, seed 2026120202, shot 0. They reuse
one draw. The [settlement reader](settled_bc.md) checks the manifests,
kernels, summaries and selected core rows. The extract pins both
manifest and table hashes without rehashing the full arrays. All
three forward darts GX, XY and YK belong to
[face 3](../row_27/eleven_faces.json).

## Two different uses of the same seam

Supply a controller for [whole exchanges](../../SPEC.md#the-local-comparison)
on these enrolled contacts, parking the faces and other stocks. Each
participant counts its own bookings. For each swap the left observer
records the right charge minus its own, the right observer the opposite.
One XY swap moves the lower to X. On a separate copy use the following
order to move K's colour to G while restoring X and Y.

| Booking | YK | XY | GX | YK |
|---|---:|---:|---:|---:|
| Left increment | +4 | +1 | +1 | −3 |

The net increments on GX, XY, YK are (+1,+1,+1). Omitting the last
booking gives (+1,+1,+4) and leaves the lower at K. Four swaps are
minimal on these three links. Moving the colour requires three, and
the lower it passes must return to Y. Reversing either complete trial
undoes it with the field parked. All three colour labels give the same
increments, so the charge comparison needs no colour measurement.

The receipt's flux entries are changes from an unspecified baseline.
The archived sibling protocol scheduled neither trial. Joint access
to the booked pairs is supplied.

## A return at P that all ten guide contacts miss

Use the [return protocol](return_work.md) on fresh copies. After one
common free field write, complete each booking sequence with the field
parked. Allow exactly one further field write with the stocks held.
Undo the whole sequence in reverse order before another field write.
At this stop X subtracts the matched unbooked reading from the returned
P reading. The same initial electric and magnetic fields cancel.

Let d be that difference for XY alone and r for the four bookings.
All three outward darts touch face 3. Their opposite faces in order
are 4, o and 12, where o is outside the eleven-home survey. Write
w for the [weight](face_price.md) of face 3 and v for that of o.
The direct launch drives faces 3 and o by −3 and +3. The routed launch
drives them by +3 and −1. The signed field update at P gives

    d = 3(w + v),    r = −3w − v,    r + d/3 = −2w.

The six guide calibrations give w = 1/9 without using P. Thus X can
test −2/9 without knowing v. Dividing by X's own direct booking jump
of −3 gives **2/27** even with a fixed unknown affine display gain.
The [local chart](rail_flux.md) gives v = 1/9, hence d = 2/3 and
r = −4/9.

For the held trial append XY to the four bookings. X is vacant and Y
again holds the lower, so the last jump is −3. The net jumps (+1,−2,+1)
sum to zero on face 3. None of faces 4, o and 12 touches any of the
ten guide links. All ten returned contrasts therefore vanish, while P
reads **r + d = 2v = 2/9**. The [forward check](test_tap_stock.py)
also doubles the outside area as a control. That halves the held P
reading and preserves both the ten zeros and r + d/3. The zeros apply
at this stop only. P is a participating seam in these trials.

From RER run
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.tap_stock`.
Append both manifest paths to repeat the bounded archive check.
