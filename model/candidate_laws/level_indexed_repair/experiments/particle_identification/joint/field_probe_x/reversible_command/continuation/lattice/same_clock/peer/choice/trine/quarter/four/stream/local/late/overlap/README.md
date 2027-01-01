# A remote payment moves one rhythm and a later payment restores it

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1479.** In one uninterrupted history observer 0 counts returns from 5 and 7. Their individual frequencies stay fixed. The number of simultaneous replies **in the same local group** goes from 700 to 705 and back to 700. A control moves one payment and the restoration fails. This is a measurable relative phase of two recurring signals. The paid routes explain the shift. A coherent quantum superposition is still an open premise.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=returned-phase) · [Reversal records](restore.json.gz) · [Detector and proof](READOUT.md) · [All comparisons](periods.py)

## What 0 sees

Start from the cleared [22-station tree](../../../README.md#the-counter-from-local-books) using the [B program](../../FORECAST.md#what-was-withheld) on seed 1479. No warm grant follows. Give 0 60,000 units in one batch. It can now make many groups of three payments, one each to 3, 5 and 7. Between one triple and the next, look for a receipt from 5 and one from 7. Score each separately, then both together. Even an empty intake is identified by the following triple. No shared clock or test for silence enters the count.

| First triple in a window of 5,445 | From 5 | From 7 | Both | Both in control |
|---:|---:|---:|---:|---:|
| 3,000 | 2,144 | 1,815 | 700 | 700 |
| 16,000 | 2,144 | 1,815 | 705 | 705 |
| 26,000 | 2,144 | 1,815 | 700 | 705 |

**Operation.** Grant one unit to 75 at its 285th new receipt. In the middle window 0 finds the entire original word of 5 advanced by **2,593 places** around its cycle. Each corresponding return from 7 and 3 remains in place. Later give the other eleven units below. Every bit of the original word of 5 returns in the last window. In the control move the remaining grant at 75 to 29. Now 0 finds an advance of 1,816. The two 705 readings conceal different shifts.

| Station | 5 | 14 | 29 | 48 | 75 | 31 | 50 | 46 | 27 | 71 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Weight $h$ | 2144 | 987 | 376 | 141 | 47 | 441 | 147 | 189 | 63 | 63 |
| Full budget including the first unit | 2 | 0 | 1 | 1 | 2 | 0 | 2 | 0 | 2 | 2 |

The [laboratory](restore.py) funds each station at the intake containing its own new receipt $12h$. Only 75 gets an earlier grant. On the moved-grant control 5 receives two payments together and the grant is logged at 25,729 with trigger 25,728. Both priorities and both service traversals reproduce the result.

## Predicting the shift

Restrict the contact matrix $A$ to this ten-station branch. The reader verifies $(3I-A)h=5445e_5$. Use the [cyclic payment accounting](../../../README.md#the-counter-from-local-books) modulo 5,445, assigning zero weight to 0 and collection. Every input from 0 adds 2,144. An external grant vector $g$ adds $h\cdot g$. Thus a return to the same cycle with the same internal phase account must advance it by

$$
s=2144^{-1}\,(h\cdot g)\pmod{5445}.
$$

The complete budget is $(3I-A)\mathbf1$, so its advance is zero. The one-unit shift at 75 and the moved-grant difference follow from the same formula. Whether the word actually comes back on this cycle is tested separately.

On [independent continuations](phases.json.gz) with 48,000 at 0, compare triples 16,001 through 21,445. The windows again have the same two marginal counts. The [pulse program](phases.py) uses each sender's own new receipt. We forecast the first four shifts and counts before running these tests.

| Where funded | Receipt | Units | Measured advance | Both |
|---|---:|---:|---:|---:|
| 75 | 285 | 1 | 2593 | 705 |
| 29 | 2280 | 1 | 4409 | 739 |
| 46 | 1140 | 1 | 2781 | 700 |
| 27 | 380 | 3 | 2781 | 700 |
| 27 | 380 | 1 | No circular match | 699 |

**Why the last case matters.** The difference of the two leaf weights, +1 at 27 and −1 at 71, gives another payment account modulo three. It has zero input at 5. A lone unit at 27 changes it. Three leave it unchanged. The first account alone would suggest 927 places for one unit. No rotation fits. Equal individual frequencies by themselves do not certify a phase operation.

## A signal forecast using the same calibration

From [a short prefix at 0](prefix.json.gz) we [froze](forecast.json) the full subsequent payment words on all 22 stations, the reports from 5 and collection totals on two trials under both priorities. One trial supplies only the 48,000 at 0. The other adds a single unit at 27 on its 190th new receipt. The detector uses the chart, the known funding program and 0's new entries through the first issue of triple 1,925. For the first 375 groups it also uses one bit per direct receipt from 5, the parity of the change from 5’s first reported credit. No earlier date, initial door, remote book or seed enters the forecast.

**All 88 signed books matched**, including the part of 0's reply held back. The first difference at 5 is new entry 13,102, or 13,101 under reversed intake priority. At 0 a return from 5 moves from group 5,549 to 5,548, changing new entry 23,167. The 2,184th direct report advances from 6,551 to 6,552 new receipts at 5. The only additional payment to collection is at 27 itself. The effect at 0 has crossed several stations with no net extra delivery to 0. The readings date a response including local handling. They do not separate waiting from flight.

| Signal at 0 without the extra unit | Least observed period in triples | Returns | Local receipts per period at sender | Net units per period |
|---|---:|---:|---:|---:|
| From 3 | 1,919 | 861 | 2,583 | 1,058 |
| From 5 | 5,445 | 2,144 | 6,432 | 3,301 |

The first 26,311 complete groups repeat with those periods. The counts are coprime to their periods, excluding shorter repeats. Compare the sender's own receipt numbers on matched payments from 0 one period apart. **One startup exception** occurs on 3's first interval under ordinary priority, 2,582 rather than 2,583. Every later matched interval has the stated length. The net units are issues from 0 less receipts back. Independently, the stations report 14,506 and 15,952 payments to collection over the whole baseline purchase on the two branches. These are predicted work counts. Their identification with physical energy remains open.

[Acquisition and forecast](held.py) · [Books including the pilot](held.json.gz) · [Why 0 can infer these answers, and what it cannot infer from isolated payments](READOUT.md)

[The price of a pulse](bids/README.md) compares three paid jobs at each sender against the two rates heard at 0.
