# Three payments exclude clocks that only count the signed contacts in a gap

**2a and 2b · 1744, four switched grants.** On the [same signed books](README.md), observers 7 and 20 can reject an entire class of clock comparisons by matching three original payments. Neither observer received a grant. Even zero delivery times are allowed. At x = 15 observers 36 and 31 see the obstruction *inside their repeated signed words*.

Number each direction of payment separately from release. At 7 take its 200th issue to 20, its 175th receipt from 20, and its 202nd issue to 20. At 20 mark the corresponding receipt, issue, receipt. Number all signed postings on each worker's book from one after the grant. Every x gives the same cuts.

| Intake order | 7 | 20 |
|---|---|---|
| Ascending | 1198, 1204, 1210 | 1043, 1050, 1055 |
| Descending | 1198, 1203, 1210 | 1044, 1050, 1056 |

Call the two successive durations on each book L and R. In any common comparison, with issue no later than receipt, the first interval at 7 encloses the first at 20. The second at 20 encloses the second at 7. Thus

$$
L_{20}\le L_7,\qquad R_7\le R_{20}.
$$

**The prediction to test.** If an independent clock at 7 gives equal durations then 20 must give a second duration at least as long as its first. More generally $R_{20}-L_{20}\ge R_7-L_7$ in common units. Fixed positive gains per worker suffice for comparing signs. There is no assumption of simultaneous starts.

Suppose on each worker the duration of either gap depends only on the six counts in it, one per outgoing door and incoming slot, increasing strictly when a count grows with none smaller. Allow a separate nonlinear rule per worker, setting and priority. In particular each signed contact type may have its own positive price. Count the postings completed after the first cut through the next cut.

* Ascending, 7 has one of each symbol in each gap. At 20 the first gap has one of each with an extra receipt in slot 1, the second one of each except that receipt. Thus $L_7=R_7$ and $L_{20}>R_{20}$.
* Descending, 20 has one of each in each gap. At 7 the first lacks slot 2 and the second has that slot twice. Thus $L_7<R_7$ and $L_{20}=R_{20}$.

Both contradict the two inclusions. Slots start at zero. Charging each gap from its initial posting up to but excluding its terminal one also fails. Use payments 78, 69, 80 in the same directions. In both priorities the six counts at 7 increase weakly component by component and those at 20 decrease weakly, with at least one strict change.

## Inside a repeated interval

At x = 15, use 36 in place of 7 and 31 in place of 20. Mark payments 56, 88, 70. The three local positions at 36 are 335, 377, 419 and at 31 are 468, 528, 587 ascending or 467, 528, 587 descending. The two completed counts at 36 agree in every slot. At 31 the first gap exceeds the second by one receipt from 28, plus one from 18 in descending order. The same contradiction follows. For the initial-posting convention use 68, 98, 72. Each test lies inside the first of two equal signed words at both ends. Cut at issues to the other worker numbered 25, 25+m, 25+2m, with m = 126 at 36 and 176 at 31.

Run **python3 -IBS three.py** next to [read.py](read.py). The check uses the archived pages and reconstructs the intake priority from settlement. These comparisons are retrospective. They leave clocks sensitive to order, phase or other records open. The two words in successive short gaps need not be identical. The exclusion applies to using only their counts on those gaps. It imposes no such rule on whole turns and supplies no independent measurement of proper time.
