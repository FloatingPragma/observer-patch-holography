# Can two neighbouring observers infer a fixed rate for their clocks?

On all **64** counted source preparations, ordinary payments between 57 and 34 rule out a specific clock and propagation model when the two homes receive their funding in small instalments. The proposed model allows an arbitrary clock origin at each home, a positive constant conversion between their receipt ticks, a different constant travel time in each direction, and unknown phase within every stamped tick. No choice meets all the direct tickets. A separately mounted one-receipt marker at 34 changes the measured clock ratio on the same contact. Both tests use the original native payments on the four counted preparations. [Plan and held test](PLAN.md)

## A direct measurement without a return-time assumption

57 and 34 are neighbours. Each outgoing payment carries a sender, door, directed ordinal and payload which its recipient confirms. Compare two payments in the **same direction**. Let p be the elapsed receipt credits on 57's own book between its two endpoint events and q the corresponding elapsed credits at 34. One end is timing issues and the other receipts. No reply and no clock zero is required.

If one 34 credit represents r positive units of 57's clock and the one-way delay is constant, the two intervals must agree up to unstamped phase. Allow each event to lie anywhere within its whole credit. Then p−1 ≤ r(q+1) and r(q−1) ≤ p+1. Apply these inequalities to every same-direction pair in each train, allowing each direction its own constant delay. An empty intersection disproves the model. A nonempty intersection passes this necessary test and need not specify a complete fine-time calendar.

On opening 1502, mask 5, donor 0, two comparisons on **34→57 alone** suffice. Tickets 676→680 give p=15, q=12, requiring r≥14/13. Tickets 663→672 give p=23, q=26, requiring r≤24/25. The bounds are incompatible. Allow the delay to vary by at most W in units of 57's credit between each selected pair. The same comparisons give 14−13r ≤ W and 25r−24 ≤ W, so at least one delay must change by **one such unit** for any positive r. Whether receipt credits are affine physical durations or these paid contacts have a physical propagation time needs an independent measurement.

## Equal funding in two ordinary drives

Each opening has eight backgrounds at 9, 4 and 6 and the earlier donor is either 0 or 3. We matched the entire original source book before each test. After clearance, 57 and 34 each received 24 units, either all at once or as eight grants of three apiece with ordinary clearance between grants. Every eligible home took part. Both drives end with the same counts of **every paid word at every home**, and have the same directed ticket identities at the measured door. The order and dates can differ.

| Test at 57 and 34 | Discovery 1500, 1502 | Held 1507, 1508 |
|---|---:|---:|
| First eight direct tickets in each direction after single admission exclude a common rate | 0 of 32 | 1 of 32 |
| Complete single admission excludes a common rate | 32 of 32 | 29 of 32 |
| Complete eight-instalment drive excludes a common rate | 32 of 32 | 32 of 32 |

The held short-train exception is 1508, mask 6, donor 0, which requires r≥9/10 and r≤3/4. The three full single-admission exceptions are 1507/mask 2/donor 0, 1507/4/0 and 1508/1/0. Their permitted intervals are [1,106/105], [1,1] and [1,1], respectively. The first eight tickets can miss the later inconsistency. In the instalment drive the two strongest contradictory gain constraints give lower bounds of at least 1/2 of one 57 credit on the discovery samples and at least 4/17 on the held samples for how much at least one direct duration must change. [Discovery readings](discovery-readings.json.gz) · [Held readings](held-readings.json.gz)

## A controlled clock reading on that same door

On a fresh copy 57 and 34 took turns paying once through each of their three doors. All other service was held. For a second control we inserted one separately funded turn by 19 between the endpoint turns. The same eight directed tickets traversed the 57–34 door in each direction in both copies. In each cycle 57 received only from 34; 34 received first from 57, and in the marked case also from 19 before sending to 57.

| Service control | 34's credits from receipt to next reciprocal issue | 57's credits from issue to return | First-to-last direct span, 57 / 34 | Allowed r with full within-tick uncertainty |
|---|---:|---:|---:|---:|
| Alternating endpoint turns | 0 | 1 | 7 / 7 | 3/4 to 4/3 |
| Same turns with 19's marker | 1 | 1 | 7 / 14 | 2/5 to 8/13 |

Both ranges held on all 64 preparations. The marker physically advances the receiving observer's record clock. All arms distinguish those two service programs; the ratio in either control carries no donor or background information on this menu. The reciprocal issue is paid from a funded endpoint. A returned unit's identity would require separate evidence. These data constrain clock and travel interpretations of this adjacent paid contact. They supply no independent free tracer, physical length, gravitational redshift or shell volume.

Use `python3 -ISB read.py --cohort discovery` and repeat with `--cohort held` to verify both books and all bounds. Use `python3 -IB acquire.py --cohort discovery` and repeat with `--cohort held` for native reacquisition with NumPy. Both scripts accept `--area` pointing to `annular_balance`. [Discovery source and timing books](discovery.json.gz) · [Held source and timing books](held.json.gz)
