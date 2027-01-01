# D hears both signals on receipt 505

**2a and 2b · [Two exchanges](README.md) · [Budget trials](cut.json.gz) · [Replay](hidden.py) · [Collider replay of the budget control](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-exchanges)**

H defers its 449th payment to D when it starts with one unit less. D has no new entry during the deferral. Can H predict D’s receipt and when the answer will arrive on H’s own clock? Yes for these 32 comparisons. The prediction uses the opening, H’s own entries before paying P for the 449th time and the full-service branch return rules. It reads neither D’s book nor the later H entries. This is a test on an existing archive. The figures were known before writing the reader.

## Counting the payment at D

On Level 2 the branch runs H → D → E at 33, 38 and 37. On the bounded Level 202 patch it runs through 3, 10 and 25. D pays H, a collector and E in cyclic order. E pays D then two collectors. They open with one resident each. Neither receives a preparation payment.

Consider eight successive purchases at D. D gets eight payments from H and one back from E. It issues nine times, three to H. E’s third issue goes to a collector, leaving no further payment back to D even if H waits. The [eight-purchase enumeration](hidden.py) checks this with each priority. The same doors recur.

By purchase 448, D has 56 copies of that word. Its next payment from H is receipt $56\times9+1=505$ at entry 1,009. D pays H immediately at entry 1,010. Match that answer at H by its ordinal $56\times3+1=169$ on the directed contact. Both openings give D the same first 1,010 entries.

## Counting the answer at H

H has received 813 times and paid $3\times448$ jobs. With 534 extra units initially, it can pay P, C1 and D. With 533 it can pay only P and C1. P always pays back in this interval. The [55-purchase recurrence](README.md#a-frequency-an-echo-and-a-work-threshold) puts C1 at the same response as groups 9 and 10, one then zero. H pays C1 as usual in group 449. In group 450 skipping the payment to C1 can only shorten its next batch from the same starting door. A batch with no payment to H cannot gain one this way. H therefore receives two payments before the deferred issue to D.

In the first case the return intake contains P, C1 and D. In the second it contains P and D. Count through D in H’s registered receiving order. The dates below give H’s credit on sending and on hearing the answer.

| Placement | Priority | 534 | 533 |
|---|---|---|---|
| Level 2 | Forward | 813 → 815 | 815 → 817 |
| Level 2 | Reverse | 813 → 815 | 815 → 816 |
| Bounded 202 | Forward | 813 → 816 | 815 → 817 |
| Bounded 202 | Reverse | 813 → 814 | 815 → 816 |

Each prediction holds for all four exchange choices. The same D reading and zero intervening receipts at D accompany **one, two or three receipts at H**. At Level 2 with forward priority even the H interval agrees while the dispatch date changes. A signed entry orders the issue relative to H’s other receipts. Assigning it a position within an elapsed interval still needs an independent clock or propagation assumption.

Run `python3 -IBS hidden.py` for the comparison. Run `python3 -IBS check.py` to verify the full books and the return rule.
