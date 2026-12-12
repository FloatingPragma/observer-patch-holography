# Can one pair tell whether the charge came back?

**Yes.** After delivery the listening pair sees 1/3. Its next reading
is 7/18 if the charge returns and 13/18 if the receiver keeps it.
The field still carries a signal after a completed return. Three signed
comparisons reconstruct formation, delivery and return separately,
allowing any real size and either sign for each transfer.

[Plan](DESIGN.md) · [Receipt](record.json) · [Native replay](timed.mjs)
· [Exact inverse](replay.py) · [Lean implications](Timed.lean)
· [Extent of the calculation](GUARD.md) · [Three noisy cosine averages](COSINES.md)

A [separate comparison with a delayed repair](WAIT.md) lets A recover
the share sent to H for every positive integer wait, using paired
readings one update apart. Its calibration uses two short measurements.

## Who compares what?

Use the [charged lead](../../row_02/catalogue_balance/LISTENERS.md) at
footprint 79044661257994, Level 202 radius 7,904. The run is
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The archive fixes the contact geometry. These additional comparisons are
simulated on matched copies. The programme supplies the appointments.

1. A (1553752664) starts with the double. H (1553752688) is vacant.
   Compare at A's slot 2 and H's slot 0. Keep both product orders and
   both coin results of the strict repair. H keeps its product.
2. A exchanges the other product with vacant B (1553752667) using
   slots 1 and 2. Send it back on the same seam at the third comparison.
   The two products are back in their original places. They remain separate.
3. After each operation advance the [area-weighted field](../../../SPEC.md#electric-seams)
   once at step 1/3. Observer 1553752691 at slot 0 port 8 compares its
   change relative to an idle copy with 1553752689 at slot 1 port 10.
   The peer sees the opposite sign. These three local records order the
   readings. No elapsed time is inferred. All other writes, the exterior
   and the initial electric and magnetic readings match between copies.

Use raw units of e/3. Let x be the change in A's outward electric record
towards H at formation, and y and z the changes towards B at delivery
and return. Read each change across its operation before propagation.
The increment supplied by the [local comparison](../../../electric.py)
depends only on the stock transition. This allows the replay to add it
to the propagated field. The **listener** uses only the result after each
field update. The owners disclose their increments for checking afterwards.

## Calibrating without assuming a return

Send an intact double down A–H at the first appointment on one copy,
and A–B at the second on another. Leave it there in both cases. Denote the
triples by H and J. A unit sent down A–B at the third appointment would
give the one-step response J₂ by time translation. For any measured
triple (a,b,c), the three transfers in parent units are therefore

    X = a/H₁
    Y = (b − H₂ X)/J₂
    Z = (c − H₃ X − J₃ Y)/J₂.

No prior about the sum, the sign or the inverse enters these divisions.
A common nonzero meter gain cancels. The independent [geometry check](GUARD.md)
gives, at unit gain,

    a = −x/9
    b = −13x/54 + y/9
    c = −137x/486 + 13y/54 + z/9.

The [finite proof](Timed.lean) gives x = −9a, y = 9b − 39a/2 and
z = 9c − 39b/2 + 233a/12. These equations have full rank. Fewer than
three scalar linear comparisons leave a nonzero common null direction
for three unrestricted impulses. This applies even with adaptive settings
on a given transcript. The same answers select the same next comparison.
If only the initial split is asked for, fewer readings can suffice.

## What the pair reports

| Preparation | a | b | c | Recovered X, Y, Z |
| --- | ---: | ---: | ---: | --- |
| Idle | 0 | 0 | 0 | 0, 0, 0 |
| Intact to H and parked | −1/3 | −13/18 | −137/162 | 1, 0, 0 |
| Intact to B and parked | 0 | 1/3 | 13/18 | 0, 1, 0 |
| Strict, charge goes to H | −1/3 | −13/18 | −137/162 | 1, 0, 0 |
| Strict, charge goes to B and back | 0 | 1/3 | 7/18 | 0, 1, −1 |
| Same delivery, return omitted | 0 | 1/3 | 13/18 | 0, 1, 0 |
| Two equal halves, B sends its half back | −1/6 | −7/36 | −37/162 | ½, ½, −½ |

Each strict order occurs with both coin outcomes, each term at weight ¼.
The same answer follows on a nonzero matched opening. With A initially
holding charge −S, H and B vacant, local balance and a full swap identify
x with minus H's product charge and y with minus A's product charge.
Thus the three records establish X + Y = 1, XY = 0 and Y + Z = 0 on
each sharp term. On a separately balanced preparation with integer raw
stock charges and matched local updates, the [cut theorem](../ChargeSector.lean)
excludes a sharp half on every calibrated cut. For the isolated weak
reading keep the compensating colours outside. The timed comparison
alone leaves absolute balance and the other owners’ inventories unchecked.
A mean
over orders loses this distinction. With matched routes the mean of the
two endpoint traces is exactly the half trace.

There are ties. Sending the double to B and back gives the same electric
record as sending the entire negative single and bringing it back.
Sending the double to H and moving no other charge duplicates the
other order. A neutral trip is invisible. Identical impulse histories
stay identical through any further free field evolution. A receiver
can distinguish the double from the single by a [separate comparison
with a vacancy](../../row_02/catalogue_balance/LISTENERS.md). The strict
guard fires on the double. Neither the timing nor that guard establishes
free motion or a mass.

With exact calibration, an error of at most ε on each signed difference
gives errors at most 9ε, 57ε/2 and 575ε/12 on x, y and z. For the sum
x + y the bound is 75ε/2, and for y + z it is 235ε/12. Errors strictly
below 9/575 per difference separate the listed whole and half predictions
by nearest half-step in all three coordinates. Arbitrarily small nonzero
splits require an exact implication or a lower bound on their size.
The receipt uses exact rationals. A mismatched opening or an additional
source would require independent controls.

## A shorter comparison and its failure

On separate copies put formation and delivery before the same update.
The pair reads (y − x)/9. For known x + y = S the difference of the
squared parent and measured responses is 4xy/81. Equality forces one
zero and one S, even for signed transfers. The design mentioned an
overshoot with the same difference. Under fixed total that is impossible.
The signed control (−3/2,9/2) doubles the magnitude. With a changed
total, (1,4) passes the magnitude test while the timed inverse recovers
both nonzero writes. The [cosine proof](COSINES.md) gives a related
conditional test for ensembles with additive noise.

## Why the source still matters

With a fixed total and a true inverse, the full timed record is
X times the intact-to-H trace plus (1 − X) times the intact-to-B-and-back
trace. This identity follows from linearity for every real X, every
fixed sequence of free updates and every matched opening. It predicts
the quarter, half and overshoot controls on the real field. The material
repair, reciprocal reports and local conservation admit
[all these alternatives](../catalogue_pairs/SELECTION.md) under a
changed electrical assignment. The [registered producer](../catalogue_echo/PRODUCER.md)
selects the endpoints before the comparison. The experiment establishes
the reading on this law. An independent reason for that selection is
still required for OW-01.

From the research repository root, with the Collider alongside it, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_01.single_listener
python3 -B -m "$m.replay"
python3 -B -m "$m.replay" --mounted
python3 -B -m "$m.guard"
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_01/single_listener/Timed.lean
~~~

The first run uses the stored chart and checks the pinned Collider
engine and the earlier four-pair receipt. The next two require the
[archive](../../../RUNS.md#local-data-and-collider). The replay verifies
the manifest and reads block 1486 of seven arrays. The independent
check also uses 1485 to reach the next ring.
