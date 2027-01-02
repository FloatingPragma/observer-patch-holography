# Opposite orders on the same first suppliers

**2a and 2b · OW-26 and OW-27.** The first payer at 4865 predicts the first signal at **4650, 4433 and 4652**. Move one unit between two vacant stations. Both sources still make the same second sends. The first suppliers on all six routes stay the same. Each listener changes its answer. The first two suffice to exclude any stationary delay assigned to the sequence of first suppliers, even allowing arbitrary changes in when the two sources send.

[Forecast](FIXED_SUPPLIERS_PLAN.md) · [Signed books and packets](fixed_suppliers.json.bz2) · [Replay](fixed_suppliers.py) · [Handling and pilot dates](SUPPLIER_DATES.md) · [Transfer from another preparation](SUPPLIER_TRANSFER.md)

## One early comparison

Use the [same launch and controls](TWO_ORDERS.md#search-controls-and-domain) with placement **533557**. On the low preparation at seed 1477 after twenty common units, give one unit each to 4230 and 4650 (AC), or to 4646 and 4650 (BC). Neither pair issues anything on purchase. Only 4025 is funded at launch. S is bit 16 from 4232, T bit 2 from 5546. Keep thirty turns of 4025, with the last intake.

| First payer at 4865 | Arm | 4650 (S, T) | 4433 (S, T) | 4652 (S, T) |
|---|---|---|---|---|
| 5084 | AC | (23, 25) | (49, 46) | (4, 6) |
| 4646 | BC | (25, 23) | (49, 53) | (6, 4) |

Numbers are postings on the individual receiver's book from launch. Reversing receipt priority changes only the 4433 entries to (50, 45) and (50, 53) respectively. Each pair has a local issue strictly between its members.

The first payer is in the matched payment past of both selected sends. Alternatively 5088 hears one versus two payments before its first issue, or 4437 has not heard versus has heard 4646 by its sixth posting. Both tests also precede both sends. The predictor uses no marks. The first three postings and incoming fields at 4652 match across arms. Its next posting changes. The sites and signs were selected by [search](order_search.py) before native acquisition. The earlier predictors were extracted from the records afterwards.

## Exactly which sends?

On AC and BC the source books and incoming fields agree through S's fifth and T's fourth posting, their **second issues**, to 4029 and 5317. To test attribution start at each first detection, follow its matched issue and then every earlier incoming payment carrying the mark recursively. Stop each branch on reaching the home. The only exits found are precisely these second issues. If the search continues at home, S's first issue appears too. It went to 4033 and the mark returned before the second issue. No independent copy bypasses the selected exit.

Follow just the first suppliers as [defined here](TWO_ORDERS.md#how-much-variation-can-a-change-of-route-explain). Each recorded sequence is unique under that rule, in both arms and priorities.

| Destination | From 4232 | From 5546 |
|---|---|---|
| 4650 | 4029, 4230, 4439, 4650 | 5317, 5088, 4865, 4646, 4437, 4650 |
| 4433 | 4029, 3830, 3637, 3828, 3635, 3826, 4025, 4224, 4433 | 5317, 5088, 4865, 4646, 4433 |
| 4652 | 4029, 4230, 4439, 4652 | 5317, 5088, 4869, 5092, 4871, 4652 |

In the **full** marked ancestry of each primary detection neither of the other listeners occurs. At 4652, S on AC also has a marked predecessor at 4650. We keep this third observation separate. Its order was predicted correctly.

## What must change?

In any stationary delay model let $d_u$ be S's delay minus T's to listener $u$. Allow a different T minus S launch difference $r$ on each loading. The first two listeners require
$$
 d_{4650}<r_{AC}<d_{4433},\qquad
 d_{4433}<r_{BC}<d_{4650}.
$$
Impossible. This covers arbitrary functions of each fixed sequence above including prices per directed contact or per successive payer, relay and destination. Even separate strictly increasing displays at each site in each arm preserve the order.

**The ordinals, payloads and other work at a relay can change.** From its first T receipt through the T issue to 4433, 4646 pays 4865, 4437 and 4433 on AC. On BC it pays only 4437 and 4433. The first T delivery to 4433 is the eighth payment from 4646 to 4433 on BC alone. Two fitted examples show the scope of the exclusion.

* Price each transfer on the listed route at one, except the eighth payment from 4646 to 4433 at nine. Use T minus S launch differences 0 and −3. With S launched at zero the three predicted arrival pairs are (4,6), (9,5), (4,6) on AC and (4,3), (9,10), (4,3) on BC.
* Instead count **all** issues at each intermediate station from first marked receipt through forwarding. Charge one except $c$ on 4646 to 4433. At 4652 even these issue sequences agree between arms, so a fixed launch difference will fail. With S minus T launch difference $x$, the three S minus T gaps are $(x-3,x+10-c,x-2)$ on AC and $(x-2,x+8-c,x-2)$ on BC. The strict signs require $c-10<x_{AC}<2$ and $2<x_{BC}<c-8$. This is possible exactly for $10<c<12$. At eleven take $3/2$ and $5/2$ respectively.

These examples reproduce the signs only. A more demanding [contact calibration](SUPPLIER_DATES.md) also accounts for the other matched payments and the intervening waits. It leaves the physical clock scale and its relation to motion and field response open. No detector of free fall or coherent quantum phase has been supplied by these marks.

Run `python3 -IBS fixed_suppliers.py` and, with the project environment, `python3 -IB acquire_two_orders.py --fixed`. The two budgets, both priorities and traversals, muted S and the fifty remote grants have the [same checks and extension](TWO_ORDERS.md#search-controls-and-domain) as in the first experiment.
