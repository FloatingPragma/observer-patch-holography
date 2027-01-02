# Nine payments on another worker’s clock

**2a and 2b · [Opening 1744, setting two](../README.md).** Observer 32 marks posting 4 and every twelfth posting thereafter, counting both signs from release. In the repeating stretch **exactly nine payments by 25** separate successive marks. Three go to 8, three to 26 and three to 32. Worker 25 can keep time using only payments to 8. No constant duration, common origin or bound on handling enters this count.

There is a separate test of signal delay. Give 37 an extra grant when its intake reaches receipt 77. Before 32 first reports a different sign, 25 pays 26 **three or four times on the blank, exactly five times after A**. This separates the two delays on a third worker’s clock at receipt 77 even if each handling time is free. At 73, 75 and 78 the bounds meet or overlap.

## What the comparisons use

The [checker](read.py) keeps each signed book in order. Match the $j$th issue on a directed contact to the $j$th receipt there. Keep issue before receipt. These are all the order constraints used for dating. An admission also lies between the two local postings that bracket it. The stored concurrent positions of *other* observers at admission are withheld.

For an event $e$, find the last posting of worker $v$ that leads to $e$ and the first that $e$ leads to. Follow outgoing contacts forward and incoming contacts backward, improving the reachable boundary on each book until no improvement remains. On a given contact the earliest available issue gives the earliest receipt, so this search misses no path. Count the issues of $v$ through the lower boundary and strictly before the upper one. This brackets the number completed before $e$ in **every** ordering consistent with those books.

These bounds are sharp for that order information alone. Between the forced boundaries one can insert $e$ at any cut of the issue chain. For two ordered events choose the two cuts in order. This respects the induced order on the chain and those events, hence extends to the whole finite order. A separate record of simultaneous actions or a restriction on handling could narrow the bounds.

## A finite bound for every worker

At the marked posting 32 pays 25. A previous payment from 25 to 32 precedes it, and the return arrives at 25 before 25 pays again. These two contacts put the mark between **consecutive issues** of 25. On repetition, both ends of the bracket advance by nine issues. This holds on all seven [reachable cycles](../README.md#why-arbitrary-payment-dates-work-on-1744), both priorities, with the sources still loaded and the marks in the interior. Directly, the four marked postings in each of 150 archived windows gave all 450 exact intervals.

More generally write $r_v$ for the number of issues at $v$ in a repeat. Compare two marks of 32 that are $m$ cycles apart in the same repeating stretch. The number of intervening issues of $v$ is in

$$[m r_v-w_v,\ m r_v+w_v].$$

| Worker | $r_v$ | Maximum $w_v$ |
|---|---:|---:|
| 25 | 9 | 0 |
| 11 | 15 | 12 |
| 13 | 12 | 9 |
| 16 | 12 | 10 |
| 32 | 6 | 0 |

The checker gives all 38 rates and bounds the uncertainty by 16 issues everywhere. It reconstructs three consecutive copies of each cycle, aligning 32 to its release count modulo twelve. Each matched contact stays inside a copy because issue and delivery occur within the same service. For the middle mark it finds both causal boundaries inside these three copies for every other worker. Those paths translate together by $m$ copies. Thus the whole bracket translates by $m r_v$, and subtracting the two resulting cuts costs **one** bracket width. Allow one intact copy on either side of the measured stretch. Longer finite stretches are [realizable by increasing the release](../RELATIVE.md#remove-the-need-to-select-a-repeating-stretch).

In particular the ratio of issue counts at 11 and 25 converges to $15/9$ on these comparisons under arbitrary waits. Even if the marks at 32 are hidden, an interior interval bounded by issues at 25 can lose at most one partial cycle at either end. This gives the same limiting ratio. Any common dating in which both long-run issue frequencies exist and are positive must preserve it.

## Following the marks of 11

Record `+` for a receipt and the outgoing door digit for an issue. Mark the **last** posting of either seven-entry word `+20+++1` or `++12+++`. For each mark compute the first posting reachable on another book. This dates the earliest contact through which that mark could be reported using the signed paths. It says nothing about whether the worker sent a separate payload.

The following offsets are checked from release in the 114 windows with no duplicated donor. For block $m$ add $30m$ at 11, $12m$ at 32 and $9m$ to the issue count at 25. A dash in the preparation denotes neither donor. All 640 marks pass.

| Preparation | Mark at 11 | Last predecessor at 32 | First descendant at 32 | Issues completed at 25 by its first descendant |
|---|---:|---:|---:|---:|
| — | none | | | |
| B or both | 8 | −4 | 5 | 5 |
| A alone | 23 | −2 | 11 | 7 |
| Both | 23 | 4 | 11 | 8 |

For example, at ordinary priority the path for 8 to 32 is $11→0→3→6→21→32$. For 23 it is $11→0→5→8→25→32$. Under reverse priority the latter path reaches the earliest posting for both. At 25 itself the reverse-priority A-only case uses $11→18→17→26→25$. The checker verifies the sequence of actual payments on each path.

Thus for the pair the first descendants come **six postings apart at 32** and **alternately three and six issues apart at 25**. The latter gaps in *all* postings at 25 are 6 and 12 under ordinary priority, 7 and 11 under reverse priority. The cycle check establishes these spacings independently of the finite windows and without assuming that the index at 11 has the same origin after arbitrary admissions. One or two marks per cycle give one or two first descendants per nine issues at 25. These are frequencies on specified record clocks. Equal spacing on one such clock does not require equal spacing on another.

### Does the earliest path go through 18?

Now require the path to include the direct receipt at 18 identified by the [second detector plan](../frequency/PLAN.md). Posting 8 at 11 pays 18 itself. For mark 23 the next payment to 18 is posting 25. At these receipts 18 has issued $12m+1$ and $12m+7$ payments respectively. Recompute the first descendants starting there, using only the older signed books.

| Mark | Preparation | At 32, subtract $12m$ | Issues at 25, subtract $9m$ |
|---|---|---:|---:|
| 8 | B or both | 9 | 6 |
| 23 | A alone | 11 | 7 |
| 23 | Both | 13 | 10 |

For the pair, forcing the route through those receipts gives gaps **4 then 8** at 32 and **4 then 5** on the issue clock of 25. Both counts per cycle survive. An observer claiming the two earliest contacts at 32 already contain reports from those two receipts at 18 would be wrong on both dates. This comparison concerns reachability. The signed books here contain no test of what 18 actually remembers or passes on.

## A changed sign after an extra grant

Use the [arrival comparisons](../ARRIVAL.md) and the first different sign at 32 against a matched reference without the extra grant. Actual receipt 77 at 37 is the end of an intake at posting 152 for requested thresholds 76 and 77. Count from the grant between 152 and 153. The results agree for both thresholds and priorities.

| Start | First change at 32 | Issues of 25 before grant | Before change | Intervening issues | Of these, to 26 |
|---|---:|---:|---:|---:|---:|
| Blank | 162 | 113–115 | 123–125 | 8–12 | 3–4 |
| A | 170 | 113–115 | 129 | 14–16 | 5 |

At the grant 25 has already paid 26 exactly 38 times in either case. Even four workers suffice for the separation. Write $I_j$ for the $j$th issue of 25. On the blank $I_{113}$ precedes the grant by the path through 26 to 37. The change precedes $I_{126}$ via the payment back from 32. With A the grant precedes $I_{116}$ via 26, while $I_{129}$ precedes the change via 32. At actual receipt 75 the full issue intervals overlap at 14 and 15. Counting only issues to 26 gives 3–5 on blank and 5–6 after A. At actual receipts 73 and 78 those counts are 1–3 and 3–4. The strict separation is specific to 77 among these matched admissions.

**What would force a longer elapsed delay?** In a strict common dating the blank delay lies inside $I_{113}→I_{126}$, while the A delay contains $I_{116}→I_{129}$. Hence a single independent comparison suffices. If the second span lasts at least as long as the first, the A delay is strictly longer. The two spans have the same sequence of 14 outgoing recipients, four repetitions of $(26,32,8)$ and then $(26,32)$. A stable additive duration per outgoing contact would suffice, even with unequal contact weights. The books leave this calibration open. With free waits one can stretch either run inside its delay without changing any count or limiting ratio. The delay includes local handling and the response of the chosen detector.

Run `python3 -IBS read.py` here after the parent directory’s `read.py`, `arrival.py` and `cycles.py`. This is a retrospective comparison of their signed books.
