# One observer can read the entire source

**2a and 2b · OW-26 and OW-27 · bounded Level 202.** W (…788144) can predict all 15 [exterior work bills](../README.md) on its own book. The same observer can identify which of the three sites were occupied. This gives the inputs for [six gravity tests](BINDING.md). Those tests still need independent measurements.

After the same pulse from 2, W funds one release at a time on a matched copy, as in the [first 17 launches](README.md). Continue to 52. At each clearance use a separate copy for the closing mark. W counts receipts on its own clock up to that mark, excluding it. All 15 trials give **16 returns through launch 21 and 59 through launch 52**. The difference is in which launches brought the returns.

| Sites occupied before the pulse | Returns on launch 12 | On 22 | On 32 | Bill at the three cashiers |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 1 | 6 |
| 1 | 2 | 0 | 1 | 5 |
| 2 | 2 | 0 | 3 | 4 |
| 3 | 2 | 1 | 3 | 3 |

These counts ask whether at least one, all three, or at least two sites were occupied. The cashiers work on separate copies. No conversion from ticks to seconds or jobs to mass enters this test.

## What can W distinguish?

Compare the eight direct placements at A (7), B (25) and C (…788037) and the seven other ways of funding them. The three tests below use the old independent door survey to predict the readings before inspecting the cashier bills. A launch index labels the operation. A receipt index counts only incoming payments.

| Target | Launches whose return counts suffice | Alternatively, receipts whose payer names suffice |
|---|---|---|
| Work bill | 12, 22, 32 | 1, 32, 49 |
| Exact set of sites | 7, 9, 34, 47, 51 | 1, 4, 9, 20, 32, 57 |

For each cell the last index is the earliest sufficient prefix of that kind. The stated number of entries is minimal within that prefix. The payer test needs no closing marks. Even the complete signed words grouped by launch require launch 51 for the exact set. A direct C and donor-funded B still agree through 50.

**Why a single time interval fails.** Consider every contiguous interval of launches, starting and ending at a clearance. Each of the 1,378 intervals gives equal W counts for at least one pair differing by one site. No function of that one count distinguishes every addition. Two counts suffice for the bill. Over launches 13–22 and 14–32 inclusive the pairs in increasing occupancy order are (11,24), (9,23), (9,25), (10,25). The test concerns receipt time on these operations. It places no restriction on a separate proper-time instrument.

**A control on clock origins.** Have 2 pay B and directly fill C. Compare with the same preparation plus A. The old 17 launches give W identical signed words. Replay the reported credits of every other observer involved in either history, matching payments by directed occurrence. Of 65 potential reporters only A changes. At W’s ten receipts A reports 2 twice then 5 eight times, versus 1 twice then 4 eight times. All elapsed differences agree. The [three native reporter runs](reports.py) include A. The other comparisons are reconstructions. W first distinguishes these two preparations by the launch 22 count, zero versus one, or by the payer at receipt 49, …788151 versus …788049.

## Evidence and limits

The earlier calibration predicted the launch 22 threshold, separation by 32 for additions, the five entries for the exact set, the six payer entries and the receipt 49 comparison before this extension was run. The other short tests and minima are retrospective. [The reader](returns.py) generates the lookup from the earlier survey, checks each new path at both ends and verifies **17,407 payments on 780 launches**. It enumerates all pairs of preparations and checks which ones each reading separates.

Run **python3 -IBS returns.py**. In the simulator environment **python -IB extension.py** checks the 17 old probes and [525 later probes](later.json.gz). Widths 14 and 18 agree throughout. At width 10 two border observers have shorter lists of possible payers. The first contact there is on launch 42. Comparing actual partners instead of slot numbers gives identical signed payments and closing marks on all 780 launches.

The preparation, copies, launch order and closing apparatus are supplied. The probes spend work and disturb the source. Reserve separate copies before the pulse for the physical comparison.
