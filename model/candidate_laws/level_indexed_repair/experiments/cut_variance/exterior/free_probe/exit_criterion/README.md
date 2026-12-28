# Two flights can leave through the same door twice

On the whole Level 1 screen at opening 1500, a single release from home 122 takes five transfers and a separate release from home 147 takes four. Both leave through door 1 of home 156. Clear the 122 release first and the same probe from 147 now takes **542 transfers**, still leaving through door 1 of 156. Neither launcher is the final payer. Reversing their order gives four transfers followed by 543. Both orders give identical total counts on every directed door. Terminal ordinals 80 and 81 appear in 156’s journal at local credits 236 and 239 in both orders. The intervening paid routes differ. [Matched native tickets](native.json.gz) · [Both release orders](results.json)

### The local criterion

Start from a cleared bank with one unit per working home. Make one source grant, clear it, then make one probe grant. A single extra unit moves on each flight. Suppose the isolated source and probe both leave by the same terminal door *k* at home *h*.

1. The last source issue advances *h*’s hand to the next cyclic door. It remains there until the probe reaches *h*. Starting the probe at *h* counts as reaching it.
2. To leave again by *k*, the probe must take the next door out of *h* and return to *h* before absorption. It must then take the remaining door out of *h* and return to *h* before absorption. When both excursions return, the next issue at *h* is through *k*. These conditions are necessary and sufficient for repetition.
3. If either of the other doors at *h* is absorbing, its excursion cannot return. A second outlet at the same payer therefore **forces a change** under the shared-isolated-door hypothesis. With just one outlet, either excursion may still reach a different terminal payer. The cyclic rule alone leaves both outcomes possible.

This criterion can be read from the visits of a single probe. A working neighbour confirms each outgoing and returning ticket against its own book. The final absorption is recorded as a debit by the last payer. The theorem that distinct isolated outlets protect the probe’s final outlet uses the equality of the two release-order count totals. The examples above disprove the converse. [Finite count implication](../ExitReading.lean)

### Counterexamples and controls

At Level 0/1500, release at 20 and then at 33. Observer 33 first issues terminal ticket (33,1,20) at credit 57. The probe goes from 33 to 20 and reaches 33 again at credit 58 after 98 working payments. It goes from 33 to 24 and back in two payments. At credit 59 it issues (33,1,21). The second route totals 101 transfers. The two excursion lengths count matched payments across the network; each excursion adds one receipt to 33's own clock. In the Level 1/1500 example from 122 and 147 the two excursions at 156 take 460 and two transfers. [Bilateral decoder](criterion.py)

| Whole screen and seed | Ordered pairs of distinct launchers with equal isolated outlets | Still leave through that outlet after the source |
|---|---:|---:|
| Level 0, 1499 | 828 | 0 |
| Level 0, 1500 | 290 | 2 |
| Level 0, 1501 | 384 | 2 |
| Level 1, 1499 | 17,448 | 2 |
| Level 1, 1500 | 22,362 | 34 |
| Level 1, 1501 | 19,372 | 0 |

Every working launcher was included on the six stock-four, reverse-priority openings. On these whole screens each terminal payer has exactly one sink door. The recurrence test uses the ordinary single-grant route at every equal-isolated pair; distinct-isolated pairs are protected by the count theorem. Starting both grants at the same home is tabulated separately in the receipt. By design, the lexicographically first retained distinct pair was replayed on each opening that had one. After screening, we also replayed the first case with neither launcher at the terminal payer. Every native audit runs both orders on the original bank and checks both ends of every working payment. This tests the outlet and the path; a physical direction, proper travel time or source of gravity still needs independent calibration. [Enrollment](PLAN.md) · [Native acquisition](measure.py)

Run `python3 -I -S -B criterion.py` here for the six complete pair tables and journal comparisons. Run `python3 -I -B measure.py` to acquire the selected native flights again.
