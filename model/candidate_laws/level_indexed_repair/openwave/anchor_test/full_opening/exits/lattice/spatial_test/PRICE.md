# What can one receipt tell you about later work?

**2a · OW-02 and OW-03.** Observer 11 gets the same 1,512 signed contacts on two preparations. Only one of its 756 receipts gives a different latest credit of observer 0. This changes which purchase 11 should recommend. Without that one report, a recommendation can leave two other observers short.

[Plan](PRICE_PLAN.md) · [Records](price.json.gz) · [Inference](price.py) · [Native replay](acquire_price.py) · [A larger menu breaks the rule](PRICE_TURN.md)

## Try the cheaper purchase

Settle complete Level 0 opening 1744, stock four, placement one. Clear one grant at 31. In the second trial also clear one at 33. Use the [pilot experiment](PILOT.md). Load 300 at 1, then 300 at 0 on reaching two new receipts there and two at 32 on reaching 54 there. Finish each intake. Clear and give two together at each of 33 through 37 in one batch. This restores the later payment routes. We [prove the return](PRICE_TURN.md#why-the-same-job-is-still-available) independently of the trial.

The [job](../../rhythm/frequency/local/transfer/BALANCE.md) starts after restoration. Buy any sequence of single grants, clearing each. Send one final probe from 26. Observers 13 and 16 must each collect at least three payments during that probe alone. The price counts the fewest grants before the probe, excluding the apparatus, preparation and probe itself.

| Preparation | What 18 reports to 11 at receipt 751 | With bids at 4 and 11 | Cheapest list | Receipts at 13 and 16 |
|---|---:|---|---|---|
| 31 | 853 | 2 and 2 | 4, 11, 24 | 3 and 3 |
| 31 then 33 | 852 | 3 and 3 | 4, 11 | 3 and 3 |

Count receipts locally at 11 from launch. The report gives the latest credit of 0 that 11 knows after that intake entry. The next receipt is the last before restoration here. The value belongs to a relayed report. Counting direct payments from 0 misses it. Both receipt priorities reproduce the difference. The cheaper losing trial in the first row is a deduction by replay. The two winning purchases are in the native records.

## Predict with the preparation hidden

Use blank, all singles and all sorted pairs with repetition at 38 workers, plus the 76 ordered triples (2,10,t) and (34,37,t) with t from 0 to 37. Model each possible start by [the service](../../../../../../service.c). At 11 read the issue door or receipt slot and, on each receipt, the latest reported credit of 0. Match only those data from launch. Quote a price if every remaining possibility gives that price. Quote the first cheapest list in numerical order and both detector readings only when those agree too.

For each possible start, try all shorter bid multisets before the winning one. [Order independence](../../../../../charge/coverage/all_sites/README.md) suffices because we clear before the final probe. The native acquisition exercises the selected purchase. The separate reader builds its predictions before opening those records. We knew the candidate prices, and examined difficult cases before the [plan](PRICE_PLAN.md). The result checks an inverse calculation on a known menu. Selection of the reader used these data.

| Available reading | Distinct readings | Starts with price fixed | With list and both counts fixed |
|---|---:|---:|---:|
| Signed contacts through pilot 134 | 683 | 725 | 629 |
| Add 0's reported credit on each receipt | 837 | 841 | 833 |
| Also include 18's contacts through its 200th issue | 840 | 846 | 838 |
| Complete contacts at 11 alone | 838 | 850 | 841 |
| Contacts and reports through receipt 750 | 855 | 854 | 854 |
| Through receipt 751 | 856 | 856 | 856 |
| Complete contacts and reports | 856 | 856 | 856 |

Both priorities give the table. Pilot numbers count receipts from 0 only. The comparison with 18 joins two local prefixes afterwards. No synchronisation is assumed. Through receipt 750 only the displayed pair remains unresolved. A separate control, (17,27) versus (17,36), also shares every signed contact at 11. The bare probe visits both 27 and 36 in both cases, yet the minimum changes from 4 alone to 4 then 24.

The prices zero through five occur **41, 235, 310, 178, 83 and 9** times. The listeners collect (3,3) on 839 starts and (4,3) on 17. Every bid and final probe book agrees in all 1,712 native trials. The price depends on the job and [can change under different reserve funding](../../rhythm/frequency/local/transfer/BALANCE.md). A measured price for a driven experiment still needs a link to the rest energy of an independently timed free mode.

Run `python3 -IBS price.py` in this directory. To reacquire with the repository's Python environment run `python -IB acquire_price.py`. Each panel stores priority, opening books and trials in menu order. Each trial stores signed books at 11 and 18, the relayed counts, the receipt cut before restoration, the preparation entries at 11 for audit, the bid list, the paid books and the probe books. The reader uses the preparation entries only after inference.
