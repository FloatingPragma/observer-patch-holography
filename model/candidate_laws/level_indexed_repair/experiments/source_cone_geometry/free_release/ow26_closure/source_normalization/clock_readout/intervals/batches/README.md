# Which readings survive a change in funding?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202.** W can predict the price of three jobs at exterior cashiers even when the intervening grants are hidden. W needs a receipt count, one difference between reports from C and sometimes one bit of its own issue history. The same records put one return strictly inside another on W's clock. They leave the size of the time difference open. The final law remains open.

[Plan](PLAN.md) · [Earlier single grants](../README.md) · [Independent purchase](../../../README.md) · [Five new predictions](TRANSFER.md)

[A second observer tests the clocks](CLOCKS.md). Three preparations give W the same book and price. C can predict which of two later reports W will learn. A separate batch on blank forces a product of interval spreads greater than 14 even after removing every wait between grants.

[Three clocks together](triangle/README.md) can exclude constant tick lengths even when every pair admits them. Two reports at 8 distinguish three matching preparations and predict 19, 17 or 7 payments after a new unit at 25.

[Two matching ordinary books](reversal/README.md) force different interval fractions even with a free rate and starting date for each observer on each copy. A single bit from one peer suffices to assign compatible dates on this menu.

## Two readings at W

Keep the 15 preparations of A (7), B (25) and C (…788037). Clear a pulse of three units at 2. Grant 33 more units to W (…788144) in any positive batches, with ordinary settlement after each batch. W and C are the registered pair. Supply the start and end of the series. W excludes the closing marker. Keep the grant boundaries hidden.

At W's $i$th receipt, $C_i$ is the latest credit of C that W has learned. A constant shift of C's origin cancels. Count W's receipts $N$. If there are 31, ask whether W issued more than 18 payments before receipt seven. No sender addresses enter. The table gives **all** possibilities. The right column is the price measured by the three cashiers on a separate copy of the preparation.

| $N$ | More than 18 issues | Difference | Values | Bill in grants |
|---:|:---:|---|---|---:|
| 31 | No | $C_8-C_1$ | 2, 4 | 5 |
| 31 | Yes | $C_8-C_1$ | 0, 1 | 5 |
| 31 | Yes | $C_8-C_1$ | 2 | 6 |
| 32 | Either | $C_{32}-C_{29}$ | 0, 1 | 3 |
| 32 | Either | $C_{32}-C_{29}$ | 2, 3, 4 | 4 |

An observer reading once can save both differences and select one on closing. With $N$ known, [checking every pair](price.py) leaves only receipts 1, 2 or 3 with 8 for the short book, and 29 or 30 with 32 for the long book. Given an unknown origin, one C sample adds no information. For each length two bills occur with the issue bit set. These are limits on fixed sample positions given the length and bit, within this menu. An unseen preparation could give a familiar reading.

## Where each instrument fails alone

* **W's ordinary book.** At cumulative stops 11, 24, 31 and 33, the five preparations with 31 receipts yield the same entire W book, including doors. At stops 10, 12, 25 and 33 the ten with 32 receipts do so. Thus 55 of the 105 pairs can coincide, including 28 with different bills. The other 50 differ in length even with just issue and receipt signs.
* **C's reports at W.** Blank and direct A have 18 common sequences. Blank and direct B, and blank and donor B, each have five. These exhaust the pairs with different bills, with or without a known origin. In one [transfer test](forecast.py) blank and direct A give identical C reports throughout. W has already issued 23 and 18 payments respectively by receipt seven. The cashiers pay six and five.
* **The earlier rule.** Sampling C at 1, 17 and 31 worked on all 15 single-grant series. With batches 13, 9 and 11 it gives three right, four wrong and eight missing from its table. With all 33 together it gives two right, three wrong and ten missing. The new comparison was selected after these tests.

Counting each distinct relative report sequence once gives 5,035 sequences. Exactly 20 occur at two prices. On each, the highest issue count before receipt seven at bill five is 18 and the lowest at bill six is 19. A single missed issue at the threshold can change the answer. The method assumes complete receipts and issues.

## When W knows three stops

Write $N(t)$ for receipts at W after clearance of $t$ units. The [first prediction](PLAN.md) used the earlier paths and the independent purchase. It holds for every subdivision that clears at 13, 22 and 33. At these stops the four triples are $(6,16,31)$, $(7,16,31)$, $(7,16,32)$ and $(7,17,32)$ for bills six down to three.

$$
\text{bill} = 59 - N(13) - N(22) - N(33).
$$

No two fixed counts suffice, even among the 75 single-grant clearances. The [check](verify.py) exhibits a collision in each of the 2,775 pairs by testing the 15 preparations. This comparison uses external stops. The earlier table uses only the supplied ends of the series.

## Comparing intervals without setting the price of a turn

After clearing 26 units, pay two together. On all 15 preparations W's next six records are identical.

| Entry | W's record |
|---:|---|
| 1 | Issue to …788105 |
| 2 | Issue to …788049 |
| 3 | Receipt from …788049 |
| 4 | Issue to …788151 |
| 5 | Receipt from …788105 |
| 6 | Issue to …788105 |

Every other participating station alternates receipt then issue, possibly ending with an unmatched receipt. Follow the next issue after each receipt and match it to the other end of the same ticket. The first launch reaches entry 5 after 16 contacts. The second reaches entry 3 after two. The later launches end elsewhere. These chains consume every entry once. They reproduce the first two excursions of single probe 27, now with the second inside the first. This pairs records by the stated turn rule. No identity of individual units is needed.

For any strictly increasing event clock $t$ at W,

$$
(t_5-t_1)-(t_3-t_2)=(t_2-t_1)+(t_5-t_3)>0.
$$

On W's receipt counter the intervals span two credits and one. That counter can stand still on issues. Neither the order nor the number of credits fixes a ratio of proper durations. For example, equally spaced entries give ratio four. Doubling just the middle gap from entry 2 to 3 gives ratio $5/2$ with the same order. No experiment here equates work with rest energy, determines free motion or establishes gravity.

## Why the interval books compose

The [native service](../../../../../../../../service.c) sends from holdings above one, advancing a cyclic door on each issue. Each half first serves one lane and then delivers to the other in fixed local priority order. A station can send at most once through each door in that half. Neither credit reports nor their origins control any door.

1. For a fixed preparation and total at W, move every grant to the beginning. Every payment of the original sequence remains legal. In a sequential listing of a half, delivery can be immediate because no recipient issues in that half. Fix a clearing listing. At the first issue by which another legal listing would exceed the fixed count at a home, the home has made exactly the fixed number of issues. Every neighbour has made at most its fixed number. Its cyclic list can therefore have sent this home at most the fixed number of payments. The holding is at most the cleared holding, at most one. That issue is impossible. Applying the bound both ways gives identical final counts, door phases and holdings. The single grants supply a finite clearing for every prefix. The bound also forces termination under ordinary service.
2. At a cleared cut only W receives fresh funding. If the opposite lane goes first, it is idle. Thus the same next batch gives the same ordered ordinary books. All payment labels on these books are zero. The [reader](books.py) checks this and joins every directed issue to its reciprocal receipt in order. The multiplicities match the sums of the earlier single paths on all 8,415 intervals. The first unit stays at W. After $i>0$ units W has issued $i-1+N(i)$ payments.
3. **Carry C's reports separately.** Every issue carries its sender's latest credit from C. Each receipt takes the larger of that value and the receiver's own report. C advances its own credit on every receipt. The two lanes ensure that the sender cannot learn a new credit between issue and delivery. A local list and the matched tickets therefore determine the next reports. Start before formation, include the pulse and never reset between grants. Exchange W and C for the reverse prediction.
4. The [finite enumeration](price.py) groups prefixes by cleared total and the vector of C credits known at the homes. Equal keys have the same possible suffixes by steps 2 and 3. Try every next cut, concatenate reports, and save the bit on exactly the interval containing receipt seven. Count the choices before merging equal readings. There are $2^{32}$ choices of the 32 internal cuts per preparation, **64,424,509,440** cases in all. These are implications of the measured intervals and the rule. Only the readings in the table enter W's decision. The vector is used to prove coverage.

## What was run

[Acquisition](acquire.py) used collar widths 10 and 14, reversing traversal during the W grants at 14. Starting after each of 0 through 32 single grants it tried every positive batch through total 33. It also measured the three complete series above. Each width reproduced the earlier single-grant reports in both directions through this stop. W's closing marks are on separate copies.

The [second forecast](TRANSFER.md) fixed all W books and both directions of the reports for five fresh funding histories per preparation before running them. All 75 histories agreed at both widths, including all 3,115 reports per width. The test reuses the source menu and interval books. It tests transfer across earlier funding histories. The exact separations assume error-free labelled receipts. The two collars test the bounded opening only.

Run `python -IBS verify.py` here. With native dependencies run `python -IB acquire.py` and `python -IB acquire.py --transfer`. SHA-256 values refer to uncompressed JSON.

* [Interval records](books.json.gz) · `77827ae8ee5d51f1c3e16fc40682b3027a09ae05103dfe1534eb3c2eac074d62`
* [Transfer records](transfer.json.gz) · `df935442b37a1aa8f96ebba871afb82f33b76364a83a8413c94d6e60c0a405f7`
