# Three observers predict the same exchange

**2a and 2b · Reference law v0.1 · Bounded Level 202, seed 1486.** At one payment, 8 predicts four receipts at 21 and three at 10. At the next qualifying payment, 8 predicts four and two. Each receiver independently predicts both counts and 8's dial position. No one needs the other observers' clock origins. All three readers use one prepared ring. Their forecasts share its dynamics.

[Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=three-receipts) · [Local books and reports](books.json.gz) · [Acquisition](acquire.py) · [Finite tables](chart.py) · [Comparison](check.py)

## What each observer compares

19 pays 8 once per turn. Count an intake at 8 by this receipt, including any payments that arrive with it. The other clocks count individual receipts. Each receipt at 10 carries the latest count from 21 known there after delivery, and conversely at 21. Reports propagate by taking the larger known count at each payment. These are the reference law's two registered readers.

Call a payment from 8 a **pulse** when it raises the count from 10 known at 21. Match the issue and receipt by their ordinal on that directed link. At 21 call the receiving entry $\ell$ and the new report $k$. On its receipt $k$, 10 already knew count $i$ from 21. Find 10's first receipt $r$ reporting at least $\ell$. Compare $\ell-i$ on 21's clock and $r-k$ on 10's. The two intervals have different endpoints. Neither is a one-way flight time.

| Intake at 8 | Dial before intake | 21, from $i$ to $\ell$ | 10, from $k$ to $r$ | Counts |
|---:|---:|---:|---:|---:|
| 226 | 2 | 114 to 118 | 50 to 53 | 4 and 3 |
| 237 | 1 | 120 to 124 | 53 to 55 | 4 and 2 |

These are the first two pulses scored at the original opening under either receipt priority. At 10 the question is whether **the next receipt's number** will reach 21 by such a pulse. The previous window ends at $k-1$. At 21 it ends at $\ell-1$. At 8 it ends before the intake whose issues are being predicted. These three cuts need no simultaneity convention.

**What arrived at 10?** In both examples the first report covering $\ell$ already includes two later receipts of 21. Across the trials, 4,920 reports give exactly $\ell$. The other 9,762 exceed it by one through four receipts (2,820, 4,008, 954 and 1,980 cases respectively). As a follow-up after observing this effect we extended the same three tables to forecast the excess. Each reader gets it right on all 14,682 pulses, using the original local prefixes and known priority. This explains how a report can combine several events. It leaves travel and handling times unresolved.

## Learn the translation once

The [seven workers](../../README.md) start with one resident unit apiece. Give 19 another 1,200 units at the outset. This keeps its three doors funded through the 360 intakes. No later grants in the main trials. Keep the two intake priorities as separate preparations for the first calculation.

* **8 reads the last 40 intakes.** For each, keep just whether 21 and 3 paid. Enumerate all 729 openings of the six other workers and close under granting zero or one to 23 on any turn. There are 2,037 reachable counting cases. From each, continue 40 turns with no such grant. The 894 resulting histories each determine one opening class, one [dial value](../scan/README.md) and one continuation. Even keeping 8's door positions leaves a tie at 39 on this domain. The dial advances by 29 places per quiet turn modulo 40. The previous 40 intakes correctly predict the first active scan in all 162 earlier books across all 40 positions.
* **21 reads its last 15 receipts and 10 its last nine.** For each receipt keep the sender and the difference between the most recent peer count in that window and the count then known, modulo three. No absolute count enters the lookup. Use one representative of each of the eight opening classes to enumerate the pulses and absences in a recurring stretch. There are 168 different windows at 21 and 72 at 10 per priority. Removing the reports leaves ambiguous forecasts even with a full cycle of senders.
* **Compare later.** Over 40 intakes at 8 there are 54 individual receipts there, 21 at 21 and nine at 10. The numbers of pulses by class are 2, 3, 3, 3, 3, 3, 3 and 2. The tables come from the finite payment rule before reading the trial answers. The external check also recomputes every dial position from opening and drive.

## What changed the answer?

At class 1, dial 14, swapping priority changes the counts from (2, 2) to (2, 1). At class 6, dial 13, they change from (3, 1) to (4, 1). Withholding priority while retaining only sender names and relative reports leaves three ambiguous windows at 21 and one at 10. **Keeping the local incoming slot instead of the sender name resolves all four.** In this apparatus reversing priority reverses the slot assignment. The two sets of slot histories are disjoint at each station. This follow-up uses that physical distinction. It would need retesting if priority changed without a slot change.

The reader checks the 1,458 main trials and 320 controls on both traversal orders. It scores intakes 201 through 320, plus two complete local cycles of potential pulses and absences at each receiver. The 12,042 main pulses and 2,640 control pulses all give the predicted triple. The repeated cycles are statistically dependent. Moving the active registers to 10 and 21 preserves all seven signed books on every main trial.

**Earlier forecasts.** For intakes 241 through 320, move every query back a full local cycle. The same tables predict the result 40 intakes, 21 receipts or nine receipts ahead of the original question. On all 9,788 pulses every prefix now lies strictly before $k$ by recorded dependencies. At 21 the prefix ends before $i$. At 8 a later issue reached 21 by $i$. At 10 the cutoff precedes $k$ by construction. The reader checks negative answers a cycle ahead too. This stronger test was added after inspecting the initial results.

**Hidden payment.** At each of eight representative openings add one unit at 23 after 100 through 139 intakes under ordinary priority. Some representatives rotate 19's opening door. It still pays every door once and the replay verifies the same quiet history at 8. The next intake cannot reveal the extra grant at 8. The dial has advanced an extra place by the end of that intake. Forty quiet intakes later the reader recovers the shifted phase. The [two-observer counterexample](../pair/README.md) shows why an arbitrary past phase need not be recoverable.

Run `python3 -IBS check.py` here to reproduce the tables and compare the books. Run `python3 -IB acquire.py` with the reference dependencies to regenerate the native histories. The paid preparation, slot layout family, quiet interval and handling rule remain inputs. A single classical cycle explains the measurements. They leave independent mode energy, propagation separated from handling, quantum interference and a common gravitational response open.
