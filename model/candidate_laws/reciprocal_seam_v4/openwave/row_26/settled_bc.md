# Which current is already in the eleven home records?

**2a · B and C share one sharp outcome.** They can predict a +3
electric increment at B and −3 at C if they exchange their settled
stocks. The original service on BC was a strict repair. The one whole
exchange actually booked among these ten links was on DL.

[Both extracts](settled_bc.json) · [Reader](settled_bc.py) ·
[Checks](test_settled_bc.py) · [Tap and face registration](../row_27/rail_match.md)

## Match the homes before comparing readings

Use [the electric release](../../../reciprocal_seam/RUNS.md)
`20261203-electric-seams-v1`, Level 202, seed 2026120202, electric shot 0.
The runs and manifest SHA-256 digests are

* r3000, `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`
* r13952, `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`

Use native keys relative to the common address base. For example B is
1597177784, C is 1597177736. Their array ordinals change across runs.
The selected core rows agree exactly. Both cuts reuse one draw.

| Home | G | A | B | C | D | E | H | J | K | L | F |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Settled load | 0 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 0 |
| Settled charge in thirds | 0 | 0 | −3 | 0 | −3 | 1 | 1 | 1 | 1 | 1 | 0 |

The charge-zero singles A,C are neutral uppers. G,F are vacant. Charge
alone cannot make that distinction. Each +1 in `types` stands for the
whole colour class. Original singles are prepared with a held reference
Φ. The [electric reader](../../../reciprocal_seam/coupled/electric_run.cpp)
reports charge on matched copies, without resolving a colour or
certifying a residual phase. Every allowed colour assignment gives the
same signed exchange currents. A coherent colour and reference can be
carried through a whole exchange and back, since the flux shift is
identical on every colour term. This does not require preparing five
identical colours or detaching any reference.

The [four-home extension](tap_stock.md) checks the two ends of receiver P
on the same draw. It gives a further possible launch on one contact.

## Two distinct operations

* **BC.** The two [material receipts](../../../reciprocal_seam/coupled/row_schema.json)
  18 and 24 record a double and vacancy before a strict write at slots
  0,2 and ports 2,1. Both identify each other as the formed partner.
  The two sharp alternatives at B,C are (−3,0) and (0,−3), with
  probability 1/2 each. B's primary change was zero. Replaying the
  joint draw at shot 1 instead gives +3 at B and −3 at C and reverses
  the predicted subsequent exchange current. Shot 1 is a control.
* **DL.** On the separate idle booking cohort, L (1597177738) issued
  the admitted sibling request to D (1597177739). Both use slot 1.
  D's outward reading changed by +4 and L's by −4. After the inverse
  both recorded zero change from preparation. There is no intervening
  field write in this record.

BC is enrolled. The sibling routes at both homes use other slots.
B and C have terminal
statuses 3 and 7. The [terminal protocol](../../../reciprocal_seam/coupled/coupled_run.cpp)
made no such reservation. Using the [v4 full exchange](../../SPEC.md#the-local-comparison)
on the settled pair is a **supplied follow-up**, with the pair available
together, stocks otherwise parked, and a controller counting its
outward exchange, field write and return separately. Reversing the
exchange restores both stocks and cancels the direct current. A change
generated in between by the free field remains. Whether this sequence
runs and how to compare its clocks are separate from the archive.

All ten enrolled primary link changes are zero. The sentinel −128
means absent, including the unbooked BC entries. No absolute starting
flux or magnetic baseline follows. The eleven charges sum to −1 in
thirds, so even a balanced preparation would need exterior flux. The
[neutral tree work calibration](rail_work.md) does not apply to this
inventory.

Run from RER with
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.settled_bc`.
Pass both manifest paths to check against the original tables. The
bounded extraction verifies the two manifests, both kernel hashes,
geometry and electric summaries, declared table sizes and digest
correspondences, then compares the selected rows. It does not rehash
the bulk arrays. The compact replay checks all ten reciprocal contacts,
loads, charge increments and the distinction between the two cohorts.
The `priority` field is a dependency depth, never an elapsed duration.
