# Can the neighbours predict Ada’s next echo?

**Level-indexed repair v0.1 · 2a and 2b.** On the complete Level 4 sphere, Ada’s first short intake starts at receipt **2437**. Bea’s reply must reach her on **2439**. The prediction needs only Ada’s first door and three neighbours’ words cut **before** she sends the mark. Every strictly increasing clock calibration respecting the payments gives that answer. Even after fixing one round trip as the unit, every constant flight time per contact strictly between zero and half a unit fits. The receipt and the physical duration answer different questions.

## How the short prediction works

Use stock four and seed 1477. A credit counts one receipt on its owner’s clock. Each working register spends the excess over one, up to three payments in cyclic order. A transfer joins two entries by directed contact and ordinal. A mark is the greatest credit of its author known to the sender. Each recipient keeps the greater report. An echo of credit s means the first receipt on the partner’s book carrying at least s, then the first Ada receipt carrying at least that partner credit.

1. Ada pays all three neighbours to start. Each full intake finances another three payments. Her neighbours can therefore align their first 813 visits by the payment each receives from her. Their first 812 groups each send her three payments in total. In group 813 only 513 and 1025 send. Those two entries will be 2437 and 2438.
2. Stop each neighbour’s book there. Bea, 513 and 1025 have 0, 3 and 2 spendable units left. Ada’s next two doors pay Bea and 1025. Bea’s next door points back to Ada. Even if every other input falls silent, Bea must now reply. Ada reads Bea first in this intake. No other neighbour can already be returning a report of Bea’s new receipt.
3. Open the books. Ada pays after 2438 and before 2439. Bea hears at **her** 2436 and sends after **her** 2438 and before 2439. The return is Ada’s **2439**. Ada and Bea respectively crossed one and two local receipt gaps before issue. Adding those counts as durations would require a conversion.

[Short test and cut positions](prefix.json) · [Predeclared tests](PLAN.md) · [Prefix reader](prefix.py)

The first three examples suggested this shorter test. On the **16 fresh cases** (seeds 20270102 through 20270109 at both priorities), eight singleton predictions were right. Two sets contained two possible answers each. Six abstained because Ada’s next two doors skipped Bea. These are conservative sets allowing independent outside inputs.

A [follow-up](supplement.py) resolves those eight from **additional** intake reports. On the two reversed cases 1025 owed one payment. Its two incoming payments from 2048 and 1030 forced the third door, ahead of Bea. On the six skipped cases, 513 and 1025 necessarily paid Ada, so her next group had to start by paying Bea. Bea’s next intake from 2 and 4 alone therefore had to occur before that group. Her following intake included Ada and financed the reply. The other two neighbours’ full intakes financed their payments. This gives Ada’s launch plus five at ordinary priority and plus seven at reversed priority. The follow-up uses evidence beyond the original cut.

## Withhold the entire receiving book

For the [original test](PLAN.md), keep Ada’s first door and **all other paid books**. This is reconstruction of a missing record from other observers, including later records. The nine replies below were singletons before opening Ada’s receipts and the stamp histories. The first column of results audits existing calls. Both columns at seed 20270101 use the same rule on a fresh opening.

| Partner | 1477 from 2437 | 20270101 from 2425 | Same opening, reversed priority |
|---|---:|---:|---:|
| 7 (Bea) | 2439 | 2427 | 2429 |
| 25 | 2448 | 2433 | 2435 |
| 8 | 2454 | 2448 | 2449 |
| 50 | 2469 | 2463 | 2464 |
| 32 | 2481 | 2472 | 2473 |
| 194 | 2502 | 2490 | 2492 |
| 200 | 2515 | 2512 | 2513 |
| 151 | 2535 | 2526 | 2527 |
| 781 | 2547 | 2524 | 2525 |

The estimate of three Ada credits per shortest contact of separation missed all 27. The eight extra partner placements are passive laboratory counters on matching copies. Even for same-lane pairs the native payment rule is unchanged. The replay checks every issue and receipt word against the original, including when reversing the enumeration of independent payers. Reversing the receiving priority is a separate change of preparation.

**Why every allowed dating agrees.** After g full groups the first eligible Ada payment to each neighbour has ordinal g + 2 on that door. First arrival at a payer makes all subsequent dispatches eligible. Follow the earliest such payment on each contact and keep earlier arrivals until none changes. This [finite search](journals.py) finds exactly the threshold crossings by induction along every payment path. A path revisiting Ada on its outward leg can start at its last departure because Ada’s own credit only increases. On the return the first entry into Ada already answers the question. Thus both searches can omit Ada’s book. Use the [three neighbours’ words](BOUNDARY.md) to enumerate possible positions of the first qualifying payments in her book. Every actual order is included. No date fit or waiting assumption chooses among the positions.

## What the 26,608 echoes measure

At seed 1477 keep calls from credit 61 with replies by 3399 across the eight additional partners. Of 26,712 starts through 3399, another 104 close later. For each leg follow the first payment to bring the requested mark or a newer one to each receiver, working back from the first qualifying receipt. Count repeated uses of a payment on different calls separately.

| Complete local gaps crossed before dispatch | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| All 909,886 steps on these paths | 230,812 | 373,036 | 295,956 | 7,649 | 2,433 |
| Of these, partner turnarounds | 4,602 | 6,761 | 14,036 | 801 | 408 |

Every issue had a following local receipt. If u learns the news at credit c and issues after credit k, its wait lies strictly between tᵤ(k) − tᵤ(c) and tᵤ(k+1) − tᵤ(c) on every compatible dating. Even zero intervening credits allows a wait. For example, 25 learned of 2437 on its own 2432 and paid after 2435. The [saved paths](results.json) list payer, first qualifying credit, credit at issue, recipient and receipt for each step of the nine withheld calls.

A later update may overtake the first qualifying news. Following the exact mark delivered at the end of each leg changes 8,916 routes. Charging the intervening updates to the original request then gives 905,086 steps with zero to 22 gaps. This comparison keeps the same endpoints and replies. The [reader](paths.py) checks both conventions from the paid words in [dependency order](paths.c), then compares both observers’ entire stamp columns with the native instrument.

**Separate native Bea control.** Of 3,338 completed calls in the window, 42 first-arrival paths used a relay. Restricting to the direct pair gives a later reply in six cases. For example 3167 returns on 3169 instead of 3171. In the other 36 the direct path still catches the same return. Counting a changed route as a changed reading would overstate the effect.

## What a fixed travel time can still explain

Use Ada’s interval from 61 to 64 as one unit E on the original opening. Suppose each working contact takes the same positive duration d in either direction. Ada’s 61 precedes her dispatch after 63. Bea receives at 64 and dispatches after 66. Ada receives at 64. Strict local order gives **2d < E**.

The bound is sharp for the **entire** signed history. Set E = 1 and choose any 0 < d < 1/2. To exhibit compatible dates, index the alternating sets of issues by h. Let N be the number of register positions, r the payer’s rank in receiving priority and i its zero-based issue slot. Put

    δ = min(d, 1/2 − d) / (3N + 1)
    issue = h/2 + (3r + i + 1) δ
    receipt = issue + d.

Every set of issues finishes before its first delivery. Deliveries respect priority and finish before the next issues. This realizes every local word and dispatch bracket. Ada’s 61 and 64 come from the same Bea slot two sets apart. Their separation is exactly one. The index h is only a construction of alternative dates. The observers use their own records. Inserting extra delay between two later sets also changes the elapsed time of the withheld call while keeping d and E fixed.

Thus even knowing the dispatch brackets fails to separate waiting from motion. A constant flight per contact allows variable multi-contact routes. This test makes no claim of a fixed straight-line distance to each remote partner. The [sharp two-clock bounds](CLOCKS.md) also rule out uniform receipt rates for Ada and Bea in a common dating. Neither a physical lapse nor a conversion to particle energy follows.

## Replay

Use Python 3.11 or later with NumPy and a C11 compiler. Run the following here. The large replay settles each opening and matching copies locally. No archived arrays or global clock are needed.

    python -IB read.py
    python -IB prefix.py
    python -IB supplement.py

The [full replay](read.py) checks the retained JSON, including every alternative rank against Ada’s actual word. Three extra reported columns and one subsequent acknowledgement recover every position on the three openings. The 27 forecasts use only unmarked words.

[Reversing receiving priority](REORDER.md) moves 22,501 of the 26,608
indirect return positions. Every first returning intake is unchanged,
and the original signed books predict every new position.

[Tracing each launch](LAUNCH.md) separates the wait for Ada to send
from the later traffic. Reversal changes the first successful issue
4,379 times. The newest Ada credit by the close of the partner’s
intake gives a stable comparison on every call.
