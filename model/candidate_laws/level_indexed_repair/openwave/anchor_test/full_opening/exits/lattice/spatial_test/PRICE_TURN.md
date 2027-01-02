# A second question on the same preparation

**2a · OW-02 and OW-03.** Two trials give observer 11 identical journals and identical incoming reports. In one a later job costs one bid. In the other it costs five. A second operation lets 11 tell them apart on the fifth new posting. After it finishes the buyer can still perform the original job on that same copy at the original price.

[Registered comparison on copies](PRICE_TURN_PLAN.md) · [Native records](price_turn.json.gz) · [Reader and acquisition](price_turn.py) · [First measurement](PRICE.md)

## Where the first measurement fails

Keep opening 1744 and the funding in the [first test](PRICE.md). Add all sorted triples with repetition to its 856 starts, keeping distinct ordered lists. This gives 10,707 preparations and 10,622 distinct responses to later probes. A response specifies where each worker would pay next. At clearance one grant there shows its first payment directly.

Read 11's signed contacts and the latest reported credit of 0 at every receipt from launch through restoration. Either priority gives 10,617 distinct books. Of the 88 two-way ties and one three-way tie, **ten pairs** disagree about the response. All ten have identical complete journals at 11 within each pair, including preparation and opening. Eight even agree on the delivered packet fields checked at 11. Two pairs differ in price and five in the first cheapest list.

| Preparation | Probe alone at 13 and 16 | After bidding at 18 | First cheapest list |
|---|---|---|---|
| 9, 18, 27 | 2 and 3 | 3 and 3 | 18 |
| 9, 16, 18 | 2 and 1 | 3 and 1 | 0, 0, 0, 0, 37 |

These trials are among the eight packet ties. Both listeners need three receipts during the separate probe at 26. The first two measurement columns follow by replay. Both winning purchases were also made directly. The other unequal prices are two on (31,33,35) and three on (31,35).

## The registered test on fresh copies

Use the [phase experiment](PHASE_TURN.md) on a second copy. Give one extra unit to 11 after the intake containing pilot 113. We tried the two unequal prices before registering the remaining eight comparisons. **All ten pairs separate** at both priorities. Nine first differ in signed contacts after posting 1,400 from launch. One differs by posting 511. None differ in either payer stream or the seven gaps on pilots 127–133.

Replacing the original reading by the changed one leaves three different pairs unresolved, including (1,1,13) versus (1,2,13). Together the readings determine all later payment directions on the stated menu.

## A shorter test without a second copy

After ordinary restoration, clear these grants one at a time in the listed order.

```text
9 17 11 3 3 15 13 5 19 11 5 7
```

Read only the incoming payers and outgoing doors at 11. Concatenate all 28 entries without a boundary between grants. The ten pairs separate by entry 17. In the example, entry five is an issue to 14 for the one-bid job and a receipt from 0 for the five-bid job. **Sorting the same grants separates only two pairs.** We selected the working order after studying these ties.

We ran the listed order, the sorted control and the listed order again in sequence, then bought the job. All 40 trials repeated the original 28 entries exactly. Every payment during the purchase and probe matched its untouched counterpart. Separately, after the intervention at pilot 113 we completed ordinary restoration and added the eleven remaining units of the multiset together. All 40 purchases on those copies also agreed. These are follow-ups to the registered comparison. Each twelve-unit test costs twelve over and above the job price.

## Why the same job is still available

Use the [ordinary service](../../../../../../service.c) at complete Level 0, with room for the journals and stock. Each worker keeps one unit and pays excess in cyclic order through three doors. The opening with stock four makes every worker pay. At any subsequent clearance each worker's last payment goes to collection or to a worker whose final payment occurred later. A receiver must spend the arriving excess. Following last payments therefore reaches collection.

For each worker $i$ let $z_i$ be a proposed number of complete turns. Suppose the grants satisfy

$$g_i=3z_i-\sum_{j\text{ paying to }i} z_j.$$

The sum ranges over neighbouring workers. The [checker](price_turn.py) gives integer vectors for the ordinary 612 grants and for the additional twelve. Adding vectors also covers the grant at 11 during the pilot with its compensation later.

1. Nobody can exceed the proposed number of payments. At the first excess all other workers have sent at most the proposed amounts. Even counting future grants in advance, the worker lacks a unit to pay.
2. At clearance after all grants, any omitted suffixes would have equal incoming and outgoing totals at every worker, with nothing left to send to collection. A nonempty suffix includes the last proposed payment. Completing whole turns sends that last payment along the pre-test last door. Its recipient must also have a nonempty suffix. Following these doors reaches collection, a contradiction.

The funding triggers occur. For admitted grants start a lower bound on final issues at the grant counts. Repeatedly add to the original counts one third of each neighbour's preceding bound rounded down separately. Every complete turn sends one payment per neighbour. With 300 at 1, five iterations give at least six arrivals at 0. With both reserves, eleven give at least 56 at 32 and at least 191 pilots sent to 11.

The extra twelve cause 396 additional issues and twelve collections. At 11 there are 15 issues and 13 receipts. Every next door returns. Each subsequent separately cleared single grant follows the original route by induction, so all bids and probe counts transfer. The books keep the extra history. The proof preserves future routes, with no claim of restoring absolute clock readings, message payloads or arbitrary feedback based on them.

## Reproduce the comparison

Run `python3 -IBS price.py --wide` and `python3 -IBS price.py --alternate` for the exhaustive menu calculations. Run `python3 -IBS price_turn.py` for the ten pairs, payment proof, minimal prices and control. Use `python -IB price_turn.py --native` in the repository environment to reacquire all 120 trials. The archive includes signed books at 11, relayed credits, local journal digests, delivered fields after the common opening, the short test books and all purchase and probe books. The native check regenerates the journal digests and delivered fields. The independent calculation checks the specified reader and future purchases.

The result gives an operational way to ask a second question before using a resource. Deterministic cyclic payments account for it. A quantum relative phase and the rest frequency of a freely evolving excitation remain open.
