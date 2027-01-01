# One observer measures a shift. Another dates a reply.

[F chooses eight dates as payments arrive](live/README.md) · [Two half turns on a complete sphere](rails/README.md)

[How H and P predict D's price](turn/mark_bill/README.md) · [Reports and prices through eight interventions](turn/mark_bill/transfer/README.md)

[P's three-payment operation](turn/README.md) · [One delayed payment at H](threshold/README.md) · [When the calibrated detector fits](support/README.md) · [A test of elapsed-time sampling](hold/README.md)

[A direction visible in intake sizes](area/README.md) · [Two answers on one release](../../../choice/trine/quarter/joint_answers/README.md) · [Jobs funded per report](turn/yield_per_report/README.md)

**2a and 2b · Only the observers have clocks.** P marks a turn after paying its three neighbours. H counts receipts from P. In 32 releases on two bounded Level 202 placements, P can measure which of two streams moved relative to the other. **The counts in each stream stay fixed.** With one earlier X report on H's clock, the shift predicts both later report dates in every release. The same comparison predicts the change in the price of a job.

[Predictions for the slow branch](SLOW.md) · [32 releases](slow.json.gz) · [What the earlier 256 releases got wrong](#the-first-attempt) · [Phase detector and controls](DETECTOR.md)

## What P measures

Use the [two branches](../../README.md). After F's 22nd intake from P give F eight units. Divide three further units between S and its leaf X. F later receives one more unit. In the example P is 662994, H is 662999 and the opening has no extra units at F or Y. Each digit below records whether that neighbour paid P on that turn.

| P's turns | S payments | F payments | Best shift | H learns X's replies | Change in P's job price on turns 45–48 |
|---|---|---|---:|---|---|
| 13–20, before either choice | 01001001 | 11101110 | 1 | Earlier report at 15 | |
| 37–44, three to X | 10010010 | 11101110 | 2 | 46, 54 | 0, 1, 1, 1 |
| 37–44, one to S and two to X | 10100100 | 11101110 | 0 | 48, 56 | 0, 1, 0, 2 |

P slides the fast strip cyclically, comparing a slow receipt to a fast receipt zero, one, two or three turns later. Exactly one shift gives three coincidences. Each other shift gives two. P can do this on its own book with no knowledge of the grants. For instance, looking two turns ahead distinguishes the last two rows. This measures **relative payment phase**. A classical pair of periodic streams explains it.

The best shift changes by +1 or −1 modulo four. Because the slow strip has period eight, two readings of its phase still fit. P checks whether S paid on the first turn where those predictions differ. This recovers the full shift $a$. In the two examples $a=1,7$. The [balance calculation](../../COUNTS.md) independently gives $a=k+3(3-k)$ modulo eight if k of the three units go to S. Eight early units at F restore its phase after a transient. P can only infer this relative to a repeating reference.

H uses its own X report at count $q_0$ between 9 and 16. The predicted reports in 41–56 have $q+a=q_0$ modulo eight. Each carries a mark showing **three H contacts** since the outgoing record. The [forecast](forecast.py) also checks the advance from X's reply at S and the next payment to H. Reversing the shift misses all 64 dates. The report test from the grant rule was specified before the releases. Recovery from the two strips was found afterwards. These are comparisons of finished books. We have no measurement of when P could deliver a prediction to H.

## A different way to ask P

On separate copies at each local turn 44 through 48, have P and D buy 360 issues each. Count fresh units requested. P spends three per turn and receives one from H. Its price therefore rises by two less the S and F payments. At D use three less the F payment and both other incoming counts from the earlier free preparation. **All 256 differences** agree on the 32 new releases. This includes 128 at each buyer.

Working backwards, P's four price changes leave two possible slow shifts in 24 of 32 cases if all eight shifts are allowed. One answer from its own S receipts in turns 41–44 resolves each ambiguity. Restricting the shifts to odd values also suffices, but uses preparation information. Both methods agree with the strip measurement. Price here measures the fresh units needed for a specified operation. The two buyers' ledgers do not yet identify the rest energy of a mode.

## The first attempt

The [initial predictions](PLAN.md) used 256 other [releases](books.json.gz) with Y registered instead of X. All 1,024 predicted Y reports arrived at H with the stated three-contact returns. But counting only F's deposits at D predicted just **128 of 1,024** price changes. D has two other paying neighbours. Including their counts from the [previous free release](../../books.json.gz) gives 1,024 of 1,024 retrospectively. Both exterior counts taken together repeat on every tested copy. The 321-unit senders can each keep paying three per turn throughout the comparison even with no income. This protects the external drive from changes inside the branches.

With eight extra units F was sometimes still clearing the grant at the first sample. The first code missed on **12 of 32** openings. Delaying just this reading by four F groups works on all 32. The second experiment used this correction from the outset. Sampling early on those copies would again miss 12 of 32.

## Replay

Run `python3 -IBS read.py` here. The [settlement replay](verify.py) checks 5,615,711 delivered payments through quiet, both registers and 1,440 purchase checkpoints. The [tests](test_payment_source.py) include all eight possible shifts. In the [native environment](../../README.md#replay) run `python3 -IBu acquire.py` and `python3 -IBu acquire.py --slow`. Both frontier orders must reproduce the same archives. Service limits locate completed local groups. Each comparison uses the observers' books. No duration is assigned to a simulator step, no common origin is chosen and the returns do not separate travel from waiting.
