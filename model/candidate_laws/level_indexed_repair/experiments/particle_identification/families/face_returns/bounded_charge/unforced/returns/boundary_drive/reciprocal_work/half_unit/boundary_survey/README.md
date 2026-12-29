# One stock work unit at every working home

The local cost of a complete turn was measured independently at all **326 boundary payers** on the bounded Level 202 chart. They used 978 grants. Working neighbours recovered 548 grants of purchasing power. The difference, 430, equals the number of collector debits recorded by the originating observers. The equality also holds **separately for every payer**. These individual prices force the stock coefficient of any conserved harmonic work meter agreeing with them to be one at all 6,426 working homes. [Local bids and tickets](books.json.gz) · [Reader](read.py) · [Replay](replay.json)

## 2a · How the neighbours measure the price

Prepare a stable opening with one resident at every working home and the original seed-1480 ready doors. On a fresh copy for each boundary payer, offer only that payer jobs until it has made three payments. Each refusal admits one grant from the common desk. Working neighbours confirm incoming payments with their own tickets. A collector debit has a payer’s record only.

On the same continuing bank, each working neighbour now bids for a return job to the original payer. Keep every earlier payment required by its ready doors, funding only a refusal. Buy precisely the same sequence of jobs on a matched dark bank that withheld the original turn. The difference in grants is the deposit’s measured purchasing power. Distinct working neighbours of one payer share a lane and cannot fund each other directly during these comparisons. The clocks are their own ordered receipts, issues and bids. [Native acquisition](acquire.py)

| Boundary payers | Grants per full turn | Working deposits confirmed by cheaper jobs | Net cost per payer |
| --- | ---: | ---: | ---: |
| 222 with one collector door | 3 | 2 | 1 |
| 104 with two collector doors | 3 | 1 | 2 |

Across 548 deposits to 400 distinct working homes, the dark return cost one grant in 178 cases, two in 187, and three in 183. Every deposit reduced its particular cost by one. Emptying the original payer first at 228 or 6259 raises the turn’s cost from three to four while preserving the working discounts. The extra grant restores the missing resident. A different ready door can change how many jobs precede a return. A complete turn still pays every door once, and a working neighbour with one additional deposit still needs one fewer grant for the same return sequence. The changed-resident control shows why the stock preparation matters.

## Why these 326 readings fix the stock coefficients

Write $h_u$ for the work assigned to one deposited unit at working home $u$, and $w_{uk}$ for the work assigned to a debit at collector door $k$. For a conserved harmonic meter, the total work on a complete turn satisfies

$$3h_u = \sum_{v\text{ working door at }u} h_v + \sum_{k\text{ collector door at }u} w_{uk}.$$

The experimental calibration requires the second sum **at each payer** to equal its measured deficit in common work units. That number is the count of its collector doors. Thus $g_u=h_u-1$ equals the average of its three neighbours' values if a collector direction contributes zero. Every worker can reach the collector on this finite graph. A positive maximum or negative minimum would have to propagate to that zero boundary, which is impossible. Hence $h_u=1$ everywhere, for signed as well as positive coefficients. The reader verifies the boundary sums and reachability required by [`real_charge_uniform`](../../../../../../../../../charge/Charge.lean). The sum calibration allows the original individual outlet prices to differ.

## What the older trials add

The earlier [6259 capture](../README.md) saved one grant on a paid return. Its positive half-unit stock calibration fails 28 of the new per-payer sums. The three-quarter calibration that fits all 72 earlier aggregate readings fails 49.

At 6259 the two collector doors have total price two. The boundary survey alone allows prices ½ and 3/2 there. In an earlier survey the entire collecting record was a single debit at 6259’s door 0, with unit aggregate price. **Combining the two measurements therefore fixes both outlets at 6259 to one.** Across all 104 paired-outlet payers, the 72 old totals impose 18 independent conditions. Both doors are individually fixed at 11 payers. There are 86 independent differences left. For example, prices ½ and 3/2 at 6250 preserve every measured total. These are possible prices of different collector debits; the stock work coefficient at 6250 is exactly one. [Exact outlet comparison](outlet_contrasts.py)

**OW-01.** This closes the ambiguity about stock work for the stated chart, preparation and complete boundary calibration. To apply the result to electric charge, observers must establish that the electric reading of independently isolatable products belongs to this calibrated class, or close a separate electric-charge theorem. A work discount by itself does not measure that coupling.

Run `python3 -IBS read.py` and `python3 -IBS outlet_contrasts.py` to verify the results. Run `python -IB acquire.py` with the native dependencies to regenerate the notebooks, and `python3 -IBS cards.py` to check the replay.
