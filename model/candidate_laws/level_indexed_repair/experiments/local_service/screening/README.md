# How many payments reach two waiting observers?

Observers 0 and 1 previously let every payment pass. From two such calibration releases they predicted what both would receive if they held their incoming work. When station 2 released 193 units on opening 1879, the forecasts were **25–35 at observer 0 and 103–113 at observer 1**. Their books contained **29 and 109**. Reopening observer 1 without another grant then sent **38 more receipts** to observer 0. Its forecast from the 109 stored units was **33–43**. These predictions use no fitted distance, propagation speed or potential. [Plan](PLAN.md) · [Calibrations, bounds and measured clocks](readings.json)

## 2a · A measurement with a competing detector

Use the ordinary stock-four settlement on the complete Level 0 sphere. Leave one resident at each working register. A grant supplies the moving work. Two enrolled working stations can defer issues while still receiving. After the free work reaches a waiting station or the original collector, release the requested station's stored surplus. An observer counts increases of its own receipt clock during each exposure.

| Source 2 releases 193 | Opening 1879 | Opening 1901 | Forecast from opening 1879 |
|---|---:|---:|---:|
| Only 0 waits | 67 | 67 | 63–72 |
| Only 1 waits | 119 | 120 | 114–123 |
| Both wait, receipts at 0 | 29 | 30 | 25–35 |
| Both wait, receipts at 1 | 109 | 110 | 103–113 |
| Open 1 first, extra receipts at 0 | 38 | 37 | 33–43 or 34–43, given 109 or 110 stored |
| Open 0 first, extra receipts at 1 | 10 | 10 | 5–15 or 6–15, given 29 or 30 stored |

On opening 1879 the first joint readings close at local credits **130 and 208**. They describe the end of the same funding exposure. The two credit numbers measure no common elapsed time. Each station received less with its competitor waiting. Across all 36 other injection sites on each opening, the separate-gate interval missed the joint measurement **144 times in 144 comparisons** at dose 193. The two-gate intervals included every reading. All 144 delayed releases at that dose had a strictly positive predicted lower count. One-unit controls show the limit of interpreting a rate as an individual flight forecast. Rounding the joint shares to the nearest count misses 42 of the 144 individual receiver readings at that dose.

**Can the waiting observers spend that work?** On independent copies only 0 and 1 may pay before any returns. Require 0 to pay station 3 and 1 to pay station 2. Each named door occurs once per complete three issues, so the original calibration predicts **8–12** and **34–38** payments on those specific doors. Both openings gave **10** and **36**. The task receivers confirmed every ticket. All stored units paid once in these challenges; the blank copies made zero payments. Across the 144 positive-dose work readings the detector forecast uses no observed capture count. [Work challenges](work.py) · [Matched task receipts](work-books.json.gz)

**Move the same funding and keep both task receivers fixed.** Let station 11 count work payments from 0 and station 10 count work payments from 1. Neither task receiver is a donor. Moving the 193-unit grant from station 2 to station 3 changes the two calibrated capture shares by $+37/91$ and $-37/91$. Before seeing either challenge this gives task-count changes of **+22 to +30** at 11 and **−30 to −22** at 10. The measured changes were **+26 and −27** on opening 1879 and **+26 and −26** on opening 1901. Both signs arise from relocating the same positive funding. Interpreting them as opposite electric charges would require a separate charge detector.

**A source check with the dose withheld.** Give the two joint counts to a reader that knows only that one of the other 36 stations was funded. It intersects the two count bounds over all positive integer doses. On opening 1879, (29, 109) restricts the source to 2, 4 or 10 and the dose to **185–204**. Moving the source from 2 to 3 gives (108, 30). Only 3, 5 and 11 then remain in the bounds, at **183–202**. Thus the two records distinguish the specified source move without being told the amount. The ranges are necessary constraints. The exact follow-up also uses the ready door that each station first paid through on its reset calibration. Enumerating every remaining integer dose and reproducing all 240 candidates on fresh native exposures gives a stronger distinction. On 1879 **only station 2**, at dose 193 or 194, produces (29, 109). On 1901, **2 at 193, 4 at 194 and 10 at 194** all produce (30, 110). The two receiver counts cannot separate those three alternatives even with the calibrated opening. No donor label enters this readout. [Exact alternatives](inverse.json) · [Independent reconstruction and native controls](inverse.py)

## Why two calibrations suffice

In each calibration put 162 grants at just one of the two stations. Every working observer returns to its initial holding after paying the same count through each of its three doors. All working contacts were used. Let $g_j(v)$ be that per-door count at $v$, divided by 162 for calibration source $j$. Give the collector value zero. From the matched receipts, issues and one input, the columns obey
\[
3g_j(v)-\sum_{w\sim v}g_j(w)=\mathbf1_{v=j}.
\]
Each sum counts the three physical doors. The reciprocal working contacts give $g_0(1)=g_1(0)=49/162$; the two diagonal readings are $70/81$. The single-gate response at $v$ is $g_j(v)/g_j(j)$. In particular either gate captures a calibrated share **7/20** of work released at the other, up to the finite count error below.

For gates 0 and 1 waiting together, choose a linear combination $h$ of the two measured columns with $h(0)=1$ and $h(1)=0$ to predict 0's count. Interchange those boundary values to predict 1's. The measured two-by-two matrix is invertible. These functions are harmonic at every forwarding station. One ordinary transfer from $v$ to $w$ changes the weighted sum of excess holdings by $h(w)-h(v)$. Over three cyclic issues at a station these changes sum to zero. One issue left over contributes a single difference; two contribute minus the third difference. Hence for $N$ units released at $s$, the receiving gate's final count $C$ satisfies
\[
 |C-Nh(s)|\leq \sum_{v\text{ forwarding}}\max_{w\sim v}|h(w)-h(v)|.
\]
The [Lean proof](TwoGateCount.lean) derives the inequality from cyclic issues, local balance, the calibrated columns and the boundary readings. This proof permits any opening directions and any legal forwarding order that clears all freely moving work. The only stored excess at the end must be at the stated gates or the collector. For these books the error is at most $363/70$ transfers in a single-gate reading and $516/91$ in a joint reading, at any dose. Taking integer bounds sharpens the forecast. When a gate reopens, the same proof uses the measured amount stored there as the new input. Work already retained at the other gate subtracts out in its clock increment.

**2b · Checking the complete records.** If each forwarding observer also gives its initial side and its number of issues modulo three, the leftover term can be evaluated with its sign. This gives the exact receipt count in all **1,152 phase and receiver comparisons**. The ranges above were predicted without those held interior reports. After every gate reopens, the final directed counts on every contact agree with uninterrupted service for the same release. The order of the intermediate receipts can differ.

The waiting apparatus selects which eligible stations may pay. Every issued unit uses the candidate's ordinary next door. The supplied contact roster, controlled funding, gates and exposure boundaries are part of this instrument. Its harmonic response predicts redistribution of captured work. OW-20 still needs an electric response on identified mobile sources, physical separations and an independently determined coupling.

Run `python3 -IBS read.py` for the cold reader. For fresh acquisition run `python3 -IB acquire.py --seed 1879` and repeat with `--seed 1901`. From the repository’s `Lean/` directory, `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/local_service/screening/TwoGateCount.lean` checks the counting theorem. The [first opening](books-1879.json.gz) and [second opening](books-1901.json.gz) contain the per-contact counts from both endpoints on every exposure, with every compact word for both calibrations and source 2.

On a bounded Level 202 patch, receivers 0 and 5 use the same count bound to identify either of two single funded stations among 6,424 possibilities with the grant size withheld. [Level 202 records and controls](level202/README.md)

Two new grants exchange the donors and the receivers. The predicted changes of −1,480 and +1,480 both occur. [Work at the two held receivers](neutral_field/README.md)
