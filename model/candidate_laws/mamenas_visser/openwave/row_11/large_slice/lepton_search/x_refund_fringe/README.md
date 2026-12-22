# What the work record does to an X arrival fringe

Two paths bring the original X to the same port with a complete field
refund. The path interference survives a copy of the final store level
and vanishes when a copy of a path-specific interim debit is kept. A
separate terminal analyzer reads X's native orbital line on the same
interference event. Selecting a path sign gives opposite signed line
readings while the pooled line mean stays zero.

## Bring the same X to the same outlet

Replay the marked X on row 6,396,870 of the 10M Mamenas–Visser run.
The archive check reproduces 1,488 sign bits and 240 terminal bits.
The source and clear stocks come from the same sweep-1 preparation
for both routes, 8→6→10→11 and 8→7→10→11. Both follow the actual forward
bookings, including intervening parked turns. Their three retained
crossings are selected on the same all-plus word, giving a preparation
probability of 1/64. The coherent path control, field clock, store and
final phase detector are supplied.
[Earlier transport and current ledger](../x_extended_rod/) ·
[Finite field refund](../x_gauss_endpoint_ruler/)

Use one common initial store of 639/512 in the stated field units.
It pays the same work on the first and second crossings, 19/60 and
9/20, respectively. The third crossing leaves store levels separated
by exactly 16069/524288. The complete terminal refund restores the same
store level and exact cold field on both arms. The remaining material
overlap includes the independently transported X and clear stocks at
all sites. The retained gates accommodate each arm in its original
orbital frame.

A supplied reversible copy gate writes a selected store level into a
separate pointer. Keeping the first, second or final store reading
leaves equal pointer labels on both paths. Keeping the third-crossing
reading gives distinct pointer labels after the refund. Applying the
inverse copy before refund restores the common blank pointer in a
separate coherent control. Leaving the store unrefunded also
distinguishes the paths.

## Read phase and the native orbital line together

Both banks independently clock the held native 10–11 turn at byte 0x18
from sweep 1000 on fresh matched preparations. Its adjacent line spacing
is about 0.21708 radians per hold. The terminal detector keeps the path
sign, the low, middle or high X line and all initial refusals. Real
and sine phase reads use separate cohorts.

With the full field refund and no work copy the real contrast is
0.46464–0.46743 across both banks and 0, 1 and 4 common native turns.
The first, second and final copies preserve this contrast at counting
resolution. Copying the third-crossing debit or leaving the store
unrefunded gives both quadratures consistent with zero. The reversible
copy control restores the real contrast. A supplied quarter-turn plate
instead moves it into the sine read.

The no-copy sine cohort gives an average of about −0.036 orbital rungs
for the plus sign and about +0.036 for the minus sign. Across both
banks and all holds the conditional counting radii are below 0.00792
rungs. Pooling both signs returns the signed mean to zero within
0.00560 rungs. The native hold's independently resolved before-and-after
orbital work pointer stays unchanged. The conditional orbital signal
is a consequence of the phase selection. It supplies no free kinetic
energy after balancing the field and work.

The finite implication gives the cross term from the overlap of
the path pointer records and the corresponding material amplitudes.
For each orbital line, adding the two path signs exactly removes that
cross term. Holding both arms by the same native phase preserves it.
These conclusions apply to the supplied controlled comparison on
the held tagged stock. A native free displacement and a
motion-dependent increment in the same physical ruler remain open.
[Lean implication](RefundFringe.lean) ·
[Mass-shell premise](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean)

## Replay

From the RER root, verify the [receipt](receipt.json) in place.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.x_refund_fringe
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/x_refund_fringe/RefundFringe.lean)
```
