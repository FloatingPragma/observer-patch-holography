# Can two transfers imitate the three beta products?

**2a · Yes, using two previously supplied neutral stocks.** The apparent
three-way coincidence has probability **.249849**. Remove either neutral
input and it falls to zero while every electric record of the experiment
stays the same. [Receipt](terminal_products.json) · [Replay](terminal_products.py)
· [Controls](test_terminal_products.py)

## What the holders record

Use the [last twelve holders](../row_13/front_gap.json) on Level 202
r7904, release `20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
This simulated follow-up borrows the [ten-seat inventories](../row_15/nine_meter.md)
and [contact registration](../row_15/nine_native.json). It supplies a
new sharp placement, separate isolated releases and terminal stock
discrimination. The earlier coherent lines are not assumed.

A positive colour C carries +1 in thirds, an upper U carries zero
and a lower L carries −3. For this test N means six C (two of each
colour), one U and two L. P replaces one L by U. These letters denote
detector classes only. The twelve seats have the following roles.

* Donor 1557806156 holds U or vacancy. Receiver 1557806145 is vacant.
* The next nine hold 1,1,2,2,3,3,U,L,L. Their last seat is 1557806850.
* Companion 1557806862 holds U or vacancy.

Start with zero exterior, all rightward electric readings equal to the
prefix charge, faces parked. The first eight of the nine supply +3 in
thirds. The last L cancels that charge. The two probed links start at
zero. Release just the last L and companion for one continuing visit,
then just the donor and receiver for one visit on their own records.
These links have priorities 43 and 44. Hold the other seats and links
fixed, without a booked transfer. Keep every trial and compare the
terminal nine's inventory, companion and receiver on that trial.

| Companion, donor at launch | Nine positive and companion L | P and companion L | Companion L and receiver U | All three P, L, U |
|---|---:|---:|---:|---:|
| vacant, vacant | .499698 | 0 | 0 | 0 |
| vacant, U | .499698 | 0 | .249849 | 0 |
| U, vacant | .499698 | .499698 | 0 | 0 |
| U, U | .499698 | .499698 | .249849 | .249849 |

The middle two launches even have the same total inventory. A positive
charge alone does not identify P. Terminal discrimination must distinguish
U from vacancy. A neutral miss can hide the coincidence. With that
calibration, total absolute error below .12 per joint rate separates
the last row from the controls.

## Charge, energy and reversal

At the companion contact either zero type gives the very same
[release](../../SPEC.md#the-local-comparison) on the two orders. The
field changes from 0 to +3 on exchange. With g = π/4 and
w² = g² + (9/216)², the probability is p = (g sin(w)/w)².
On a separate copy before reading the terminal stocks, the exchange-odd
probability o, including the field write, obeys
2g(o−1/2) = −p/12. This cancels the mean electric increase in the active
generator. No rest or decay energy has been inferred.

At the donor contact the field stays zero. A supplied U moves with
probability sin²(g) = 1/2. The disjoint preparations and visits give
p/2 for the apparent three products. Every released turn only permutes
stocks. Thus on any such fixed-inventory release, P plus separate L
and U requires **three uppers in total**. N plus its usual upper
companion contains only two. The extra neutral must already be supplied
in this dictionary.

Reverse the role order on the same twelve seats and rebuild the cuts
from the reflected charges. Now the terminal transfer uses priority 44
and the neutral transfer 43. Keep one isolated visit per role. Reversing
a link reverses the directed electric reading and preserves its square.
All four rates agree exactly in the two orientations. This checks guide
reversal only. A parity test would need a calibrated parent orientation
and a comparison of daughter directions under spatial reversal.

**OW-25 · Open.** These records can be reproduced by ordinary exchange.
Identify a neutron parent and coincident proton, electron and antineutrino
channels, close charge and energy including the neutral product, and
resolve parity violation. Other effective product dictionaries and
preparation mechanisms remain open.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_25.terminal_products`
from the repository root.
