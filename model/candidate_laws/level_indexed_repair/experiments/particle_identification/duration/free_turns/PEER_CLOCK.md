# Which listeners can time the return at 7?

The [test with longer memory](PEER_STEPS.md) compares four changes without the standard at 5.

**Observer 7 keeps the same release journal on all 240 trials.** On the first 48 trials no two listeners' journals always distinguish the five answers, even if the second listener is chosen after seeing the first journal. Three suffice. On the full set a revised reader of at most three journals recovers 238 intervals and withholds two answers. A separate calculation below establishes which intervals this instrument can measure and how detector memory can change them.

These are readings and calculations on **level-indexed repair v0.1**, bounded Level 202, q97, seed 1477. We use paid settings and supplied triggers on the [two-path instrument](PEER_SPAN.md). The intervals include handling. The final law, proper time and identification of a moving particle remain open.

## 1 · What was varied

Each trial starts after the paid turns. Buy one grant each at 12 and 46. Buy three at 16 after 7 first hears 0 (early) or after 12 first hears 5 (late). Each source route uses both triggers on all 30 pairs of settings. The numbers i and j label the [routes through 33 and 29](PEER_DIAL_PLAN.md), including the [longer settings](PEER_TRANSFER_PLAN.md). They are predictions in return units. The detector never sees them.

| First exit at 44 | Transfers preserved from the earlier 32 | Can 12 bracket the turn at 16? | Intervals recovered at 7 |
|---|---:|---|---:|
| 67 | 23 | Early only | 60/60 |
| 69 | 32 | Early only | 60/60 |
| 27 | 21 for i up to 7, then 13 | Neither trigger | 58/60 |
| 27 with two extra returns at 96 | Same as 27 | Neither trigger | 60/60 |

The forecast of 21 throughout the short route failed. All counts include the eight exact repeats of the earlier race once. These trials share a preparation. They are counts of settings, with no sampling error estimate for other preparations.

## 2a · What the listeners tell each other

At 16 inspect entries 12 to 14. For i below j expect 33, pay 7, 29. For equal settings expect 29, 33, pay 7. Otherwise expect 29, pay 7, 33. A joint intake gives an order. Its receipts can have different dates.

**At the shortest source setting these predictions fail twice.** On late 8/9 and 9/9 through 27, the replies behave as if j were 8. At 31 the third payer is 46 instead of 50. The payment toward 14 can now leave before 50 replies. On 8/9 both returns still enter one intake at 16. On late 9/9 and 10/9 no chain of the measured passages connects the two clock marks, even with all the journals. One connected component can shift slightly in either direction while keeping all strict orders and all its delays.

The [original reader](peer_listen.py) learned from 48 settings through 67 and 54 through 69. It used the fifth payer at 16 to select the other listeners. The [first test](PEER_LISTEN_PLAN.md) gave all 18 remaining answers on those routes. On 27 the original reader returned the smaller number 43 times, another number 11 times and no answer six times. Two of the 43 matches were the unsupported nines above. To check the lower bound on the first 48, group trials by each possible first listener's entire release journal. For every choice there is a group that no single additional journal can separate by answer.

**Separate test after revising the reader.** Ask 16 first. If it heard 33 fifth, consult 110 and, if needed, 52. Otherwise consult 102 and, if needed, 50 or 31. In the interference case check at 16 whether entry 13 was another receipt. We wrote down the [detour prediction](PEER_GATE_PLAN.md) before adding the returns through 131 and 170. They put 50 back in third place at 31 in all three affected releases. The revised answers matched the separate timing calculation on all 60 new trials. The other 180 are retrospective for this reader.

## 2b · What earns a number

Time the second to third receipts at 7 from 16. The unit V is the interval from receipt 34 to 35 from 0 at 5 on a separate 97-grant purchase. Match each payment on both books by payer, recipient and occurrence. A passage runs from one receipt to the receipt of a resulting issue. Its delay must repeat for the same payer, station, ordered intake, destination, issue count capped at three, issue position, destination intake and position, and last outgoing door at each end. A separate symbol marks no previous issue. The two doors can affect the delay jointly.

Use closed paths among 42 stations to constrain the delays. The signed sum around each circuit is zero. Sum along a path between the two marks, reversing the sign when following an edge backwards. The signed edge count suggests a multiple of V because V has signed count two. Accept the multiple only if subtracting it leaves an exact rational combination of the calibration equations. Different releases share no time origin. The [reader](peer_clock.py) also constructs strict dates consistent with the orders. These dates witness compatibility and never supply a measured clock.

* With the previous door at the receiving end contributing a separate additive delay, the [first extra purchase](PEER_TRANSFER_PLAN.md) and [three further routes](PEER_ROUTE_PLAN.md) left gaps. The [two changed purchases](PEER_WARM_PLAN.md) completed the calibration of the ten equal settings. Of the 48 initial releases, 26 follow from the independent purchases alone. The ten equal settings then calibrate the other 22.
* For joint dependence use 29 pulse purchases, 19 controls and the 48 [comparison releases on another source route](PEER_SOURCE_PLAN.md). Train on 69 to read 67 and on 67 to read the other three routes. No circuit equation from a test release enters its calibration. We obtain 80 readings of 5V, 64 of 6V, 48 of 7V, 32 of 8V and 14 of 9V. The two disconnected cases remain open.

**One more bit can move the zero of this comparison.** Both marks at 7 follow an issue to 16. But 7 heard 16 immediately before the first of those receipts and 0 before the other. Allow both ends to remember the previous payer. For a strict example use the integer labels k from the order check and give incoming slot s, numbered from zero, the date 16k + 2(s+1). Put issues in local order strictly between 16k − 4 and 16k − 3. Now add one only to receipts at 7 from 16 immediately after payer 0. Both datings preserve the strict comparisons. Each expanded delay repeats, V stays 32, and every tested span at 7 increases by one. The [shorter route](PEER_STEP_PLAN.md) tests differences between spans instead.

## Replay

From this directory run `python -IBS peer_clock.py`. The reader checks the pinned archives without the simulator. For native reproduction run `python -IB peer_span.py NAME` with each of `dial`, `transfer`, `route`, `reserve`, `warm`, `source`, `listen` and `gate`, in addition to the [earlier acquisitions](PEER_SPAN.md). Both service orders must reproduce the archived content.
