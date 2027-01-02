# Can two identical payment books tell which reader heard first?

**Level-indexed repair v0.1 · Complete Level 0 · 1, 2a and 2b.** The final law remains open. In one order of two grants, 4's first receipt reaches 19 on a chain of five payments. In the other, 19's first reaches 4 in three. The two readers keep identical ordinary payment histories. Even pooling all 36 non-donor histories leaves the order unknown. One delivered comparison at either reader settles it.

[Preparation and predictions](PLAN.md) · [Three-reader test](ORDER_PLAN.md) · [Conversions before testing](CONVERSIONS.md) · [Steady relays](RELAYS.md) · [Earlier exchanges](ANCHORS.md)

## 1 · What the preparation changes

Use seed 63452, stock four and placement 1. Station $u$ names home $\lfloor u/2\rfloor$ and lane $u\bmod 2$. At clearance one unit remains at each worker. In A give one extra unit to 1, clear, give one to 37 and clear. In B reverse the grants. Finish each block with one deposit of two at each donor and three at each other worker. Clear again. The opening and block boundaries are supplied. Hide the controller's cut between the single grants. The ordinary history includes the local issues, receipts, labels and local grants. Leave out only the registered partner's latest credit when comparing the expanded journals.

With one extra unit only its current holder can forward. The [ticket reader](verify.py) followed every payment of the two singles. The words below list payers, counting the final issue to collection.

| Word | Reading |
|---|---|
| $P$ | 1, 4, 17, 26, delivering to 37 |
| $Q$ | 37, 30, 19, 10, delivering to 1 |
| $G$ | 24 payments from 1 to 37 |
| $D$ | 37 pays collection |
| $E$ | 86 payments from 37, ending with 34 paying collection |

A gives $P Q G D$ then $E$ (33 and 86 issues). B gives $Q P D$ then $G E$ (9 and 110). Exchanging $P$ and $Q$ leaves each internal reader's list unchanged. Moving $D$ crosses no other worker's entry. All masks have reached 31. Both arms end the singles with the same door positions and the same last payer. The subsequent fill gives identical payment words. The block has 3,288 issues and 3,174 working receipts. Every door at a given worker has paid equally often, so its ready door returns.

The same argument repeats. Each next block starts with the same stocks, doors and saturated labels. The last payment of the fill agrees between the arms. The [service](../../../../SPEC.md) uses none of the foreign credit reports to choose the next payment. The records check the return to the same words on all tested repetitions, separately for both priorities. Repetition of the ordinary words applies while the capacity and preparation allow those repeated admissions. Giving the controller cut away breaks the tie. For instance 19 has four entries before it in A and two in B. Either donor's first entry also reveals the choice.

## 2a · What the partner report adds

The first blocks start after 98 receipts at 4 and 92 at 19. A block adds 99 and 93 respectively. At each first receipt subtract the other reader's pre-block credit from the delivered mark.

| Order | At 4 | At 19 | Earlier receipt |
|---|---:|---:|---|
| A | −2 | 1 | 4 |
| B | 1 | 0 | 19 |

Thus each reader can decide locally whether the other has already received a new mark. The [decoder](detector.py) recovers the choices from the columns before scoring the controller labels. The [opening replay](acquire.py) includes all eight three-block choices and ABBABAABBAAB, 36 blocks per priority. Both work orders agreed. Across the eight equal-length runs each donor had eight different ordinary books. Each of the other 36 had one. A separate computation from matched tickets reproduced all 17,244 native reports including the openings.

For these two registered readers assign each receipt its own credit plus the latest credit it has received from the other. The sum rises along either list. If 19 has learned of a receipt at 4, its credit at that point exceeds every credit of 19 known at the earlier receipt. The delivered credit of 4 is at least that earlier credit. Interchanging the readers proves the other direction. This gives a common order of related receipts and can leave unrelated events tied. No duration follows.

## 2b · How much can a change of clock rescue?

Any fixed dating from just the two ordinary books fails on one block. The entries are the same and their required order reverses. This includes any amount of memory or hindsight. It leaves local counts intact.

Now let each reader choose a positive scale and an origin afresh for a whole run. For block $i$ let $x_i,y_i$ be the two increasing lists of first-receipt indices before calibration. The order tests the sign of $x_i-r y_i-b$ with $r>0$. Comparing ABA with BAB, the two affine thresholds in $y_i$ would have to cross twice. This is impossible. A common increasing change after dating still preserves the order.

For $k$ blocks the $k$ lines $b=x_i-r y_i$ divide the half-plane into at most $1+k(k+1)/2$ strict sign patterns. Each new line contributes at most one more region than its number of intersections. The bound for these comparisons alone is attained with $x_i=2^i,y_i=i$. Strict convexity excludes triple concurrence and every crossing has positive $r$. If both lists advance in constant steps, only a single change of sign is possible, giving at most $2k$ patterns including the two constants. If $h$ shared bits select the lists, covering all choices requires

$$
 2^h\left(1+k(k+1)/2\right)\ge 2^k.
$$

Fitting arbitrary separate increasing conversions on every run evades this first-receipt argument. The conversions would then use information outside the identical books.

## Three extra readers suffice for the payment order

Every first receipt within 4, 17, 26 reverses relative to every first receipt within 30, 19, 10. Each of the nine comparisons needs at least one endpoint with extra information under a fixed rule. Three disjoint pairs already require three readers. The same lower bound holds with separate affine changes when comparing ABA and BAB. For one block with affine changes see [the opening calibration](ANCHORS.md).

In [the construction](common_dates.py), give 4, 17 and 26 one bit each from 19, 10 and 19 respectively. Each sees a new credit on B. Match each payment by direction and ordinal. Identify the two copies of a payment if any endpoint must keep a common date, allowing only the first two entries at these three readers and all donor entries to vary. Join the resulting local orders. The graph is acyclic. Twice the longest predecessor length dates each issue. Add one for the receipt. Removing any one of the three permissions gives a cycle in this construction. The lower bound above applies independently of this algorithm.

[The held-out code](ORDER_PLAN.md) ran for 32 blocks under both priorities. All 413,568 post-opening entries respected the [frozen conversions](CONVERSIONS.md), including two stretches that reverse the relative sizes of 19's first two intervals. These dates enforce the local books and the transfers only. The controller's hidden order across stations is additional information. The [relay constructions](RELAYS.md) also respect the separation of admissions.

Each pair was registered on a separate replica with the same ordinary words. A further retrospective check used only the one bit per block at 4 and the two training blocks to reconstruct all three pairs' columns. All 35,456 other post-opening reports agreed, excluding the 64 inputs from 35,520 reports. This reconstruction can use a bit later than the report being reconstructed. It provides no advance forecast of those reports. The separate registrations do not establish a simultaneous instrument.

## Reproduction

Run the following here with assertions enabled. [Acquisition](further.py) uses the native service in both work orders. The readers work on the stored records without running the service.

| Archive | Native comparison | Reader | SHA-256 of decompressed bytes |
|---|---|---|---|
| [Opening](opposed.json.xz) | `python -B acquire.py` | [verify.py](verify.py) | `df5886862a7afc665bd3efa9a6596e8c6c71f464fc189713592f1f051f1dc219` |
| [Continuation](further.json.xz) | `python -B further.py` | [report.py](report.py) | `ffe11862c7df97b5de97d5b146ab68b1fafa7ba44e97810deb37daa347b19b62` |
| [Relay comparison](relay.json.xz) | `python -B further.py --relay` | [relay.py](relay.py) | `c309abbff948d8eb530f1301dfa1f4b3d088a9b039c683d2c80ff340905ee102` |

Run [anchors.py](anchors.py) on the opening for the independent earlier calibration test. The tests distinguish the order of payments, the additional marks needed to date them and the repeatability assumptions on a clock. Establishing proper time would require deciding between the competing conversions by a calibrated measurement.
