# One comparison predicts two report streams and both prices

**2a and 2b · Level-indexed repair v0.1.** By P's 32nd ordinary intake, H has seen reports from X and Y on separate copies. H keeps just the date and number of the latest report on each copy. P supplies one earlier yes or no and its total income through 32. Given the planned payments and a reference income at D, these observations predict **1,184 report dates, numbers and round trips** at H and **1,168 pairs of purchase prices** at P and D.

[Prediction recorded before applying the fast calculation to X](SLOW_PLAN.md) · [Earlier Y result](README.md) · [Reconstruction](both.py) · [Payment records](../../books.json.gz)

## What was reserved

The [two placements and both registrations](../../README.md) provide 16 passive releases and 16 driven ones. Every preparation starts P, H and D with 321 units each and each branch station with one before the opening grants. On driven copies P spends an extra triple at ordinary counts 32, 44, …, 116. A purchase at a cut precedes that extra triple. The test reuses existing records. The aggregate yields and Y results were already known.

P counts receipts from H. D counts completed triples including intake. H counts receipts from P, including one more per extra triple. Match those extra receipts in issue order. In the following 96 ordinary intakes H counts 96 or 104 contacts respectively. Every release gives the following report counts.

| Reports at H | Passive | Driven | Round trips of 3, 4, 5 contacts across all releases |
|---|---:|---:|---|
| X through S | 12 | 13 | 352, 40, 8 |
| Y through F | 24 | 25 | 704, 80, 0 |

## Derivation from the records

Call the last report date at H before the first command $t$ and its number $m$, separately on each copy. The [replay](check.py) and [branch check](both.py) verify these opening conditions.

* At $t-2$, S paid X alone. F, on its own branch's corresponding date, paid two doors including Y. P's bit says whether F paid P then. These readings fix the next door in each cyclic order. Neither payer has excess left to spend.
* The leaf just received payment $m$. Its next issue goes back to its payer. It returns again after every third receipt. The opening grants affect this first identification. They do not enter the continuation.

For each later ordinary intake, S receives one unit from P. F receives one each from P and D. Both get an extra unit if P paid an extra triple after the preceding intake. Add the leaf return and any retained excess. Spend up to three in door order. Each leaf receipt updates its number. When its return reaches the payer, keep that number until payment to P carries it. P passes it to H on the next issue to H, even if that is an extra issue.

To see the round trip, let $Q(i)$ be $i$ plus the number of extra triples strictly before ordinary intake $i$. This is the position in H's own incoming sequence from P. A leaf receipt at $i$ carries H's earlier record at $Q(i-1)$. If the payer passes the returning report to P at $j$, H receives it at $Q(j)+1$. Subtract those positions to predict the contact count. The check compares against the outgoing H marks actually carried to each leaf and the returned marks at H. A late report can reflect which door was served next.

## An independent purchase

The two predicted deposits at P agree on **3,072 of 3,072** intakes. Count those deposits, one H payment per intake and the already recorded income through 32. To price 360 new issues on a copy, take 40 plus all units spent by P so far, including extra triples, and subtract this cumulative income. The 40 is the shortfall after retaining one of the initial 321 units. D uses [the same rule](../README.md) with its other doors taken from one reference release per placement. Both prices agree with the purchases at every available later cut. Ignoring just the extra input to S changes all 16 driven X report lists, 760 deposit answers and 1,024 P prices.

This extends the Y test on the **same releases**. The counts overlap. Both registrations use the same payment history, with each leaf recorded on a separate copy. This gives a common prediction of rates, returns and purchasing power on this preparation. An observer still cannot infer a unique duration of flight from the round trip. Also, the [work per report](../../yield_per_report/README.md) ratio stays at two under the drive while the measured frequency ratio becomes 25/13. A conversion to physical energy and proper time remains open.

Run `python3 -IBS both.py` and `python3 -IBS check.py` in this directory.
