# Observer 33 counts the same local clock signal on two preparations

On both the gravity pilot and the particle reference, observer 33 receives a payment from 16 and next pays 54. We added a source at their common neighbour 52. **On all three exposures, 33 could place exactly one signed receipt from 52 between its receipt from 16 and its payment to 54.** The two transfers can still be identified by their payers and recipients. Either incoming grant could have funded the payment to 54.

The gravity preparation is the published 14/2 purchase on the flight from 9. The two particle preparations are the short 356- and 358-grant releases, with the separately funded reference opened by 240's receipt from 195. We used the ordinary reference passage on both, without the third train at 293. Every dark book matches the archived ordinary passage on its respective preparation. All 27 native comparisons reproduced with reversed service enumeration. [Earlier five-transfer comparison](../TRANSFER.md) · [Native acquisition](acquire.py)

## The same event, counted on 33’s own clock

The measured tick is **33 receiving a payment from 52**. It is a contact at which 33 can compare its previous and next local entries. One tick between the two events does not require a whole period between successive ticks. No external time unit, bounded period or relation to proper time was used.

The laboratory funds 52 in one deposit on one of two already identified contacts. In the early setting this is the first 31→14 issue after release. In the later setting it is the subsequent 14→29 issue on the same identified passage. Both deposits take place at local entry zero at 52. Choosing that cut in relation to an event elsewhere is a supplied laboratory control. There is no paid trigger between those stations and 52. The new grants and their recipients follow ordinary service without a collector at 33. The original particle apparatus continues to collect the two returned signals at 195 as before.

52 begins with one resident on gravity and empty on the particle guide. Without other arrivals, a deposit of three on gravity or four on the particle guide buys the same three issues. Both openings point 52 first to 79, then 35, then 33.

| Setting with matched working balance | First signed entries at 33, in order | Receipts from 52 between the 16 receipt and the next issue | Next payee |
| --- | --- | ---: | ---: |
| Dark | Receive 16, pay 54 | 0 | 54 |
| Fund on 31→14 | Receive 52, pay 54, receive 16, pay 52 | 0 | 52 |
| Fund on 14→29 | Receive 16, receive 52, pay 54, pay 52 | 1 | 54 |

The incoming 31→14→29→16→33 portion remains unambiguous on all exposures under the one-resident accounting convention. Early funding alters which door is ready by the time the grant from 16 arrives. Later funding preserves the observed next door but changes which incoming payments could have paid for it. At 33 its one resident and the two receipts give three units. The signed tickets allow the 16 grant to fund the first issue and the 52 grant the second, or the reverse. Both allocations respect every sale and every local entry. The kernel records stock and doors, with no extra tag resolving this choice. [Early and dark records](books.json.gz) · [One-tick records](later.json.gz)

**Exactly four external grants also reproduce the same comparison in both laboratories.** On the later trigger, all three runs give the four entries in the final table row. At 33 the incoming science grant and the grant from 52 can still exchange their funding assignments. Reducing the common budget to three grants leaves the gravity result unchanged at these four entries. On both particle preparations it gives zero intervening marks and a payment directly to 54. The paid tick can therefore appear or disappear without changing the observed payee. [Matched-grant controls](same_funding.json.gz)

Run `python3 -IBS read.py` to reconstruct every bank balance and match both ends of every local transfer, check both prior dark records, and enumerate the funded continuations at 33. Run `python3 -IB acquire.py` to reproduce the three archives with the native simulator. The comparison establishes a common count on an intermediate observer. Neither endpoint of the entire five-transfer passage has been bracketed by these payments from 52. [Independent reader](read.py)

**What the mark buys at 33.** With four grants at 52 on all three preparations, the extra receipt pays one more immediate job at 33 and lowers the price of the same three-neighbour basket from two fresh grants to one. A fresh deposit at 33 reproduces all the sale words. [Native purchases and withdrawal controls](sale/README.md) · [Which grant could have funded the issue to 54?](LEMMA.md)

Observer 35 independently recognized the order at 33 from a three-receipt message relayed through 52. Two receipts alone would give four false positives. [Paid report and detector controls](witness35/README.md)
