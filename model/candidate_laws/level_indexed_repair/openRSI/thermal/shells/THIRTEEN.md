# Which reading forces 40 to look thirteen gaps back?

**2b · bounded Level 202 opening 1486.** On an archived [ninth preparation](WIDE.md) observer 19 learns that 40 has reached **853** at 19's receipt **383**. Any stationary comparison pricing the next gap by phase and up to twelve preceding binary advances at 40, even with eighteen at 19, requires **at most 852** given the three earlier comparisons below. This excludes every refit of the [seventeen prices](ONE_MORE_PRICE.md). Even a separate price for each phase and six-bit word fails. No target periods, matched starts, clearance reports or limits on relay delays are needed.

Thirteen preceding bits at 40 suffice with phase alone at 19. One fitted table preserves every date on the original eight and passes the whole additional archive, including all clearance comparisons. This is a sharp result on the length of the preceding word allowed here. Other local information, such as the amount by which the mark advanced at 19, or another type of memory may change the answer.

[Signed books](wide.json.gz) · [First six purchases in a second archive](six_cuts.json.gz) · [Exact checks](thirteen.py)

## A test before any refit

Use command, shift and route zero, thresholds 113 and 118. Take both priorities separately. Give 260 units to 8 and 780 to 23, clearing before each repetition without resetting. Each purchase delivers 192 receipts at 19 and 432 at 40. Number receipts continuously from first clearance. Subtract 122 from the mark of 40 read at 19, and 121 from the mark of 19 read at 40. Each arrow below is a delivery or local order. The [reader](thirteen.py) recomputes every delivery cited below from the signed books by matching each payment with its receipt and following the latest reachable endpoint count. The comparisons were selected after inspecting the records.

The frozen numerical table fails within purchase one. Given both local histories up to the respective final gaps and the first two deliveries below, 19 at receipt 158 should know at most 165 from 40. It knows 166.

```math
40[4]\to19[6]\to19[155]\to40[159]\to40[166]\to19[158].
```

Indeed let $a,b$ be the local dates at 19 and 40. Compare $\lambda a+c$ with $b$ using any $\lambda\gt 0$ and origin $c$. The first two deliveries require $\lambda\lt (b_{159}-b_4)/(a_{155}-a_6)\lt 1.049$. The last two require $\lambda\gt (b_{166}-b_{159})/(a_{158}-a_{155})\gt 1.225$. The price through 158 uses phase. The price through 166 needs only 40’s book through 165. This is a consistency test on the two histories. It does not require 19 to have already received 40’s book.

For a wider gap, replace $(155,159,166,158)$ by $(158,174,421,191)$. Then $\lambda\lt 1.062$ and $\lambda\gt 2.184$. Even independent relative errors of up to 17% per price cannot suffice since $2.184(1-0.17)^2\gt 1.062(1+0.17)^2$.

## Four deliveries test every table

At either station a gap ending at receipt $j$ has phase $j\bmod 3$. A receipt writes a one if its opposite mark increased, zero otherwise. Use any fixed positive price determined by phase and the preceding bits through receipt $j-1$, in the respective station's own units. The two tables may be entirely different. The records give

```math
\begin{aligned} 40[373]&\to19[185]\to19[194]\to40[439],\\ 19[365]&\to40[721]\to40[853]\to19[383]. \end{aligned}
```

Thus 40's first interval must contain 19's first interval, while 19's second interval must contain 40's second interval. Yet at each station the second interval must cost **exactly twice** the first.

* **At 19**, the intervals have 9 and 18 gaps. Every one of their preceding eighteen-bit words is all ones. The mark advances at every receipt from 168 through 193 and from 348 through 382. Each phase occurs twice as often in the second interval.
* **At 40**, the intervals have 66 and 132 gaps. In the twelve-bit windows pricing the first interval the only advances are at 381, 404 and 427. In the second they are at 721, 744, 767, 790, 813 and 836. Each advance appears in the following twelve gap prices, always within the indicated interval. The windows of influence are disjoint. The group of three visits each phase once, the group of six each phase twice. Therefore every phase with a one in each possible position occurs twice as often, and so do the all-zero words by subtraction.

The two equalities contradict the strict containments for every positive stationary conversion. In particular, remove the last delivery and use the first three. They require 19[383] strictly before 40[853]. All bits used in this prediction precede those two receipts. The reported mark 853 rules it out. This second test uses only two purchases and no date assigned by a scheduler.

## Thirteen suffice

Here is one control fitted on these histories. Retain the [previous table and offsets](ONE_MORE_PRICE.md) on the eight. Keep 19's prices throughout. At 40 extend the original seed on the left by seven ones. Read the thirteen bits from oldest to newest before each gap. Use the previous table unless the word contains 0000 or it is the length-thirteen substring starting at zero-based position $k$ in 000101000101000101 for $0\le k\lt 6$ and the phase is $k-1$ modulo three. Neither condition occurs on the eight. On the ninth they cover every gap from the one ending at 6 onward.

When either condition holds use the bits at lags 1, 7 and 13, in that order. Use units of $10^{-9}$ of the original row 1 period at 40. The provisional price is 209769 except for these entries.

| Phase | Three bits | Price |
|---|---|---:|
| 0 | 010 | 8355203 |
| 1 | 010 | 2502332 |
| 1 | 110 | 39843870 |
| 2 | 000 | 2144967 |
| 2 | 100 | 17192116 |
| 2 | 101 | 50048966 |
| 2 | 110 | 62399029 |
| 2 | 111 | 47788785 |

Set $T=10^9\sqrt{432/150}$. A period goes from the first receipt of a purchase to the first of the next at the same station. Make two exact corrections at 40.

* Phase 1 with 101 occurs once in the first period and never again. Add to this price the difference between T and the provisional sum for the first period, using the previous table's exact prices for gaps 2 through 5.
* Phase 2 with 101 first occurs in the second period and occurs once per subsequent period. Add to this price the difference between T and the provisional sum for the second period. The same slot sequence repeats thereafter.

The reader bounds both nominal misses by 45. The old prices carry at most 120 units of uncertainty each in their rational enclosures. Therefore each correction costs less than 600 units. The maximum accumulated uncertainty used inside a purchase is 1080, and the exact periods prevent drift.

On the ninth, date 19's first receipt at zero and 40's at $-1387137$ in the comparison. At 19 the fixed table gives $192/198$ in that station's row 1 units per period. Multiply its durations in those units by $198T/192$. This matches periods and keeps 40's square-root target. It makes no square-root assumption on 19's changed count. The reader finds over 208000 units of slack for every carried comparison within a purchase and between the latest final receipt and earliest next first receipt over the 104 purchases at both priorities.

This proves consistency of the longer table. It leaves the physical duration of a gap, light propagation and any gravitational clock difference open.

Run **python3 -IBS one_more_price.py** for the previous table, then **python3 -IBS thirteen.py**.
