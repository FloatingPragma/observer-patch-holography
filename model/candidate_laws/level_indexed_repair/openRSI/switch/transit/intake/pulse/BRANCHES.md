# Two paths reach the same reply at 110

**2a and 2b · bounded Level 202, q97, seed 1477.** On the [five purchases](../CLOCK.md), observer 79 counts **3, 1 and 2 receipts** while serving the [three returns](../three/README.md) at 110. Those counts match the three duration ratios obtained with repeatable delays. A fourth return already separates the two readings. One extra unit at buyer 29 also makes two distinct chains reach the same reply.

## Measure three things

Use the A and B purchases after 18's receipt 57, with one unit moved from 46 to 14. On separate copies of A grant one additional unit to each possible buyer in turn. Keep all twelve [single additions](../all.json.gz), including the nine that change later entries at 110. Use the original intake priority at 27. The first 22 post-cut entries at 110 agree on all fourteen purchases.

Match each payment by its ordinal on that directed contact after the cut. Read intervals between consecutive lifetime credits at 110. Each starts with an intake close followed by an issue to 79, and ends when the next issue back from 79 arrives. For every interval count the following.

* **Relay receipts.** At 79 count from the arrival from 110, including that arrival, through the issue back to 110.
* **Pairs.** Keep payments with both issue and receipt causally between the endpoint closes, including the endpoints. On each contact pair as many payments as possible with payments in the opposite direction. Add the counts.
* **Path lengths.** Among the 162 readers occupied at the cut, draw an arrow for a matched payment made in the [first service after an intake](../README.md#a-stronger-test-with-a-fixed-delay-in-each-direction). The arrow goes from that close to the close of the receiving intake. List every forward path between the two closes at 110 and count its arrows.

These are counts of recorded events. No elapsed time, launch price or equal delay is used.

| 110 interval | Purchases | Relay receipts | Pairs | Arrows on each path | Paths |
|---|---|---:|---:|---:|---:|
| X, 15–16 | All | 3 | 3 | 6 | 1 |
| Y, 18–19 | All except +29 | 3 | 4 | 8 | 1 |
| Y, 18–19 | +29 | 3 | 6 | 10 | 2 |
| D, 21–22 | All except +29 | 1 | 1 | 2 | 1 |
| D, 21–22 | +29 | 3 | 2 | 4 | 1 |
| Z, 30–31 | All | 2 | 2 | 4 | 1 |

The earlier [delivered counts](../three/README.md) include receipts that reached 79 **before** it heard this request from 110. At D in the five purchases, 110's latest report from 79 advances from 32 to 35. The relay itself hears the request at 35 and answers before another receipt. That is why the relay counts one.

## A check on the two paths

At Y on +29, read each bracket as the lifetime credit at the intake close. Both paths begin and end with the same two stretches.

* Begin at 110[18] → 79[30] → 52[51] → 33[74] → 54[57].
* Reach 108[26] either through 33[76] → 52[52] → 79[31] or through 75[66] → 54[58] → 81[35].
* End at 108[26] → 79[32] → 110[19].

The ten directed payment ordinals are **3,4,5,8,7,8,6,4,4,5** and **3,4,5,8,7,9,7,5,4,5**. The two arrivals at 108 belong to the same intake. Removing the matched arrow from 81 to 108 in the comparison leaves just the first path. The control changes no payment book.

At D on +29 the path is 110[21] → 79[34] → 108[28] → 79[36] → 110[22], with ordinals **4,5,5,6**. Between the arrivals from 110 and 108, 79 also hears 52. The extra receipt contributes to its relay count.

## Which observer can distinguish the purchases?

At Y, 79's entries 21–26 are identical throughout. It hears 110, pays 52, hears 52, pays 108, hears 108 and pays 110. Its report alone leaves both path counts possible. At 108, post-cut entry 20 is a receipt from 81 on +29 and an issue to 79 on every other purchase. This difference precedes 110[19] in the recorded order.

An even earlier comparison uses 110's credit 15. Count the receipts of 75 in its causal past, adding 75's opening credit. This gives 48 on +29 and 45 otherwise. The corresponding readings for 108 are 17 and 16. These predictions for delivered marks are retrospective reconstructions from signed books. The comparisons were selected on the same archive.

Run `python3 -IBS branches.py` here. The [reader](branches.py) checks the archives, both local ends of every selected payment, the paths and the earlier comparisons. It tests this fixed preparation family. An independent interpretation of any of the counts as duration remains open.
