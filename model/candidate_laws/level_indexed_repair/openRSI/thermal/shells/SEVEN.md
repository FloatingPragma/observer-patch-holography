# One early reading predicts the total at 40

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observer 3 can predict observer 40's final receipt count at **its own receipt 28** of the first purchase. It reads the latest count of 40 delivered to it, and adds 15. This works on all seven specified allocations, separately at both priorities. No reply needs to be purchased. With only the signed postings and its own grants, 3 cannot make the same distinction in 104 purchases. In that case 10 can tell 3 the answer afterwards for [exactly 23 units](MINIMAL.md).

[Forecast at 40083bc8cc](SEVEN_PLAN.md) · [Seven histories](seven.json.gz) · [Delivered readings](news.json.gz) · [Acquisition](acquire_fronts.py) · [Signed replay](seven.py) · [Early comparison](news.py) · [Test with a quantum clock](FRINGE.md)

## What varies on the same signed record?

From first clearance on command, shift and route zero, thresholds 113 and 118, repeat a grant vector of total 1040 for 104 purchases, clearing without resets. The [plan](SEVEN_PLAN.md) gives the seven rows in order. The choices came from whole-turn balance and a one-purchase recurrence. The first and last were already in [the clock control](TRANSFER_PLAN.md). All rows returned the doors on each purchase. This return makes the count identities necessary. Repetition checks the complete histories, including the returned marks.

Observer 3 counts 198 receipts from 8, 296 from 10, and 1014 issues per purchase. The full **156,832 postings**, with the payers, destinations and 104 cuts with grant 520, coincide within priority. This fixes $L=198$ at 19 and $Z=3(296)-1014/3=550$ in the [two local balances](WIDE.md#two-local-predictions-of-the-same-pair), all per purchase. Here $R=Z-G_{10}$ is the required answer at 40.

There are exactly seven nonnegative integer grant vectors on the stated six sites with these three counts on complete turns. In fact, set $g=G_{10}$ and $m=G_8+G_{23}$. Adding the two balance formulas gives

```math
748-g=L+R=312+3m/10.
```

For each g from zero through 520 this fixes m and the sum $G_{21}+G_{38}=520-g-m$. For each integer $G_8$ between zero and m the equation for L then fixes $G_{21}$ with coefficient 15 in $130L$. Keep only nonnegative integer solutions. The [enumeration](seven.py) and the seven native histories agree.

## An earlier detector

A payment carries the latest endpoint counts the sender knows. In [the native service](../../../service.c) each receiver keeps the higher value in each component. We sampled **the pair committed at 3 after each intake** in the first purchase. The pauses at those boundaries reproduced the uninterrupted signed books, endpoint marks and later reply byte for byte, including at reverse worker traversal. In the first fourteen intakes, 3 receives from both 8 and 10 each time. Three issues and two receipts give five postings per intake. The table shows the component for 40. The component for 19 agrees across all seven rows throughout this prefix.

| Allocation in plan | Receipt 16 | Receipt 22 | Receipt 28 | Predicted R | Observed R | Receipts at 40 in 104 purchases |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 129 | 132 | 135 | 150 | 150 | 15600 |
| 2 and 3 | 129 | 132 | 132 | 147 | 147 | 15288 |
| 4, 5 and 7 | 126 | 129 | 129 | 144 | 144 | 14976 |
| 6 | 129 | 129 | 129 | 144 | 144 | 14976 |

The two original controls separate at receipt 16. Row 6 shows why that test alone fails. Stop on 126 at 16 or on 129 at 22 to identify 144 earlier. Rows 1 through 3 have identical signed postings, grants and both components at every intake through receipt 26. They still admit two different answers. Receipt 28 at posting 70 is therefore earliest in the worst case for this detector. A reading inside a partly processed intake is outside the comparison.

The first 28 receipts and the preparations were examined in the reduced service before reading the native marks. The rule adding 15 is confined to this seven-row family. An [eighth allocation](SIX_CUTS.md) defeats it even at the same budget. Two later readings recover both totals for arbitrary fixed repeated grants. The [independent three-row comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/48fc8e4555/model/candidate_laws/level_indexed_repair/openRSI/thermal/shells/THREE_REPLIES.md) also gives a two-batch reply. In particular it predicts a per-purchase total, not a lapse of 15 units of time.

## If only the signed book is available

At 10 count receipts from 23 in the block and divide by 104 to obtain R. After clearance give 10 batches of 18, 4 and 1. The agreed controller admits the latter two immediately after the indicated numbers of new issues at 10. At 3 count ordinary postings from the agreed reply cut, with neither trigger disclosed.

| R | New issues at 10 for the two triggers | Posting 18 at 3 | Posting 24 at 3 |
|---:|---|---|---|
| 144 | 23, 31 | receipt | issue |
| 147 | 25, 31 | issue | issue |
| 150 | 25, 30 | issue | receipt |

This code was chosen in the reduced service and checked on every native continuation. The three 26-posting books have identical counts of each symbol. **Order alone carries the answer.** The [exhaustion](MINIMAL.md) covers schedules triggered by payments at 10, allowing arbitrary batch sizes at a fixed total. Fewer than 23 units yield at most two books. The supplied controller implements a later comparison. It gives no earlier measurement.

## What the clock hypothesis adds

If the [two endpoint clocks](WIDE.md#which-release-does-the-comparison-predict) transfer, the three different L/R values require three masses in that common band. The net spending fraction at 3 stays $520/1014$. Under a third fixed clock at 3 on the [original line](TRANSFER_PLAN.md), squared proper durations divided by the original gain squared and by 104 must be

```math
(7/8)L+(55/24)R=2013/4,\quad 4081/8,\quad 517
```

for R = 144, 147, 150 respectively. The coefficients follow by substituting the original affine counts, since every squared duration on a common static interval is a linear combination of the two independent endpoint rows. A clock that assigns durations from just 3's signed book and grant cuts cannot do this. The early detector supplies the missing distinction. Establishing the elapsed times and a response of freely moving probes still requires an independent calibration. [A common prediction for the two descriptions](FRINGE.md) uses 19 and 40 alone.

Run **python3 -IBS seven.py**, **python3 -IBS news.py** and **python3 -IBS minimal.py**. In the project environment run **python -B acquire_fronts.py --seven** and **python -B acquire_fronts.py --news**. The latter checks the entire first archive while reading the extra local pairs.
