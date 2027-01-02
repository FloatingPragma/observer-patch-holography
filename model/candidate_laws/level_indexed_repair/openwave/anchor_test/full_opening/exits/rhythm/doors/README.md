# One grant can reverse the reading at 32

**2a · OW-02, OW-03, OW-30.** Keep the [calibration at 32](../README.md) and change only the worker given one grant. A grant at 14 saves one bid and looks like the blank. A grant at 4 saves nothing and looks like 34. This limits the calibration to its tested preparations. The same measured work can give different phases, and the same phase can accompany different work.

[Forecast](PLAN.md) · [Native books](records.json.gz) · [Acquisition](acquire.py) · [Offline replay and proof](read.py)

## Read the rhythm, then buy the job

Settle complete Level 0 opening 1744, placement 1, stock four. Clear the preparation. Give 96 units to 1 and another 96 to 0 on the intake reaching its second receipt since launch. Wait for clearance, then repeat the release on the same copy. Every worker gets exactly the same signed page twice. Credits continue to count up. Both traversals give the same pages for each receipt priority.

Read 32's postings 97–130 within a release, writing D for `++--` and S for `+-+-`. Each three-letter word repeats. Even the identities of the payers and the outgoing doors agree within each displayed pair for each priority. Use [the same job](../../TWO.md) after the second release. Clear the bids one at a time, then send a unit from 26. Count receipts at 13 and 16 during that probe only.

| Preparation | At 32 | Predicted saving | Shortest winning bids | Actual saving |
|---|---|---:|---|---:|
| Blank | DSS | 0 | 7 then 14 | 0 |
| 14 | DSS | 0 | 7 | 1 |
| 34 | DDS | 1 | 14 | 1 |
| 4 | DDS | 1 | 0 then 24 | 0 |

Each listed completion gives both listeners three receipts. Each zero-bid probe misses. We ran the blank and all 38 single preparations with both priorities and traversals. For each we ran no bid, all 38 single bids and a winning completion where needed. For higher prices the checker excludes all cheaper bids by enumerating multisets. [Order independence](../../../../../charge/coverage/all_sites/README.md) fixes the final doors for any order of the same bids, hence the probe receipts.

## How often does the calibration carry over?

These are the 36 single preparations outside 34 and 37. Grade the sign words against the [three original readings](../README.md) from posting 97 over four periods. For comparison with the forecast, count any cost above two as zero saved.

| Cost | Right | Wrong | Outside the three words |
|---:|---:|---:|---:|
| 1 | 5 | 3 | 2 |
| 2 | 5 | 6 | 7 |
| 3 | 2 | 2 | 2 |
| 4 | 1 | 0 | 1 |
| Total | 13 | 11 | 12 |

Six single grants make the job cost three, at 1, 2, 10, 15, 31 and 36. Two other single grants make it cost four, at 21 and 28. The first acquisition attempt stopped at 21 because the search ended at three. Expanding the search resolved both higher costs. With signed savings those last two rows have **no** correct readings. The [34-entry reader](../RELATIVE.md) with payer comparisons makes at least one wrong call among the 159 windows for 11 preparations in ordinary priority and 14 in reverse. With signed savings these counts rise to 15 and 17.

**A separate opening.** The [price calculation](read.py) also checks opening 519 with A at 33 and B at 34. The blank, A, B, AB and BA have the same prices 2, 1, 1, 0, 0 as on 1744. The joint phase table already fails on these five. The duplicates AA and BB have prices 1 and 2 on 519 instead of 1 and 1 on 1744.

## How much of the record can hide the price?

For the blank and the 30 single preparations costing at most two, **any 183 consecutive signs** within the 192 suffice to identify the price on this menu. Any shorter length can fail. A grant at 13 costs two bids and a grant at 14 costs one, yet postings 4–185 agree. In ordinary priority even the signed bytes agree there. Allow all 38 singles and the exact price takes **186 signs** in the worst case. Grants at 2 and 24 cost three and two, yet signs 1–185 agree. These longer readings use a table calculated after seeing the runs.

For equal loads $6n$ with $n\ge16$ within register capacity the sharp lengths are $12n-9$ and $12n-6$. The [repeat check](../anywhere.py) finds a return of the doors, lane and all other balances for every start. Both sources can pay in full through this return and each loses six units per turn. Increasing both loads by six therefore inserts twelve postings at 32 and leaves the later probe unchanged.

To verify the bounds, the checker groups all windows at the claimed lengths by signs for $n=16$ and checks that each group has one price. The windows omit at most nine signs at the start, or ten for the shorter controls. The insertion can be moved to **offset 60 inside each window** because the signs repeat every twelve across all those cuts. Thus one can recover the shorter run by deleting each added block at offset 60. Conversely the two equal windows stay equal when the same block is repeated. A fixed short sample of the rhythm cannot generally price the job.

Run `python3 -IBS read.py` here. With the native dependencies run `python3 -IB acquire.py` to reproduce the archive.
