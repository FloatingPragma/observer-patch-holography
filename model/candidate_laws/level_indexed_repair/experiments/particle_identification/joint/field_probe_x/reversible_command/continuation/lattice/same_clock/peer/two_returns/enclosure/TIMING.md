# The short reply that distinguishes two clocks

[How X could cancel a phase change caused by each local operation](kicks/README.md)

**2a and 2b · Equal flight as a testable assumption.** Compare two responses on the first [reserved release](pilot.json.gz). S 662829 receives a payment and pays X. Y 662980 receives a payment and pays F. **Does Y take as long as S, or twice as long?** Two assignments give these different answers while respecting every delivered mark and local payment order on 16 releases. The entire comparison uses observer records. No date is read off the settlement scheduler.

[Preparation and clocks](README.md) · [Predictions before this release](PLAN.md#a-timing-control-with-one-order-reserved) · [Exact check](dates.py)

## First try the old dates

Use the [two grids and transfer assumptions](../../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/leaf_prices/README.md) from the short-interval experiment. Let P and H share a period T. Within a group assign their six codes phases $(0,1,3,r,s,t)$. Take $(r,s,t)=(13,14,16)$ at T = 19 and $(12,13,15)$ at T = 17. Every matched delivery takes d = 4 slots. Set the origin by P. Shift H by $1+d-s$ on the first placement and $3+d-s$ on the second to match the P payment received on H's code 4. Other stations may use fractional slots. Each successive local operation must be strictly later.

For a leaf receipt first reported at H on contact q, the old date was $(q-3)T+s$. The FA releases already contradict this extension to changed funding. Count operations from one.

* At the first placement F84 pays P97 before F85 pays Y29. The date for P97 has phase t in that same group. Equal flights would deliver to Y first because $s<t$.
* At the second placement F76 pays Y25 before F77 pays P86. P86 has phase r. Equal flights would deliver to P first because $r<s$.
* The slow branch fails separately on that second placement. In SA, S42 pays X15 before S43 pays P92. In SB, S114 pays X39 before S115 pays P256. The old prescription gives the two receipts in each pair the same date.

Thus changing the lengths of the slots while preserving the phase order cannot rescue those dates. This concerns applying the old calibration outside the original releases.

## Use the outward mark and compare the outgoing payments

Use $kT+s$ as a first estimate, where k is the H count actually known at the leaf. Inspect the uninterrupted block of issues that paid the leaf. If it also paid P earlier and P's receipt phase is at least s, use P's phase plus a positive offset δ instead of s. If it paid P later and P's phase is at most s, use P's phase minus δ. This is an assignment made after comparing the books. A leaf need not know P's later payment at the time of its own receipt.

On measured groups take the span g of F's codes 34 immediately before 5 as indicated below. On the second placement set F's gap 45 to $t-r$ where P supplies the 5. This preserves the proposed span $t-2d$ on F's 452. The reader tests each prescription with the [exact flight constraints](../../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/equal_flights.py). It pins the P and H groups and reported leaf receipts through H contact 104 and checks strict order on the entire release through settlement. A pass gives an assignment. It supplies no independent reason for the assumed equal flights or local rates.

After the single and paired trials, we reserved one further order at both placements. Pay F one unit at 16, S one at 32, S seven at 48, F seven at 64 and both eight at 80. The first placement has 20,222 deliveries and 42 marked leaf receipts in the test window. The second has 19,116 and 43. The last line below was tried **after** seeing these releases.

| Rule | Earlier releases fitting out of 14 | First reserved | Second reserved |
|---|---:|---|---|
| 19, old date, no F transfers required | 4 | fails | fails |
| 19, δ = 1, g = 1 | 14 | fits | fits |
| 19, δ = 2, g = 1 | 10 | fails | fits |
| 17, δ = 1, g = ½ | 14 | fails | fits |
| 17, δ = 1, g = 1 | 3 | fails | fails |
| 17, δ = ½, g = ½ | 14 | fits | fits |

## Where the competing clocks disagree

Here a number after a letter counts local operations. Parentheses give the codes at the two ends of an interval. Use $f=T-t$ and $s-r=1$.

1. On the first placement P256 → S114 < S115 → X39. S117 then pays P257. P256 has phase 3 and P257 phase r, both in group 49. X39 knows H count 49 and gets phase $r-δ$. Subtract the two flights. The interval $S(41)=r-3-2d-δ=f-1-δ$ must be positive. At T = 17 and δ = 1 it is zero, independently of any F price.
2. On that same placement Y29 has phase $t+δ$ in group 18. Y30 pays F86. F87 receives from P98, phase zero in group 19. Subtract the flight from Y and the gap g before F87, allowing for the flight from P. This gives $Y(32)=f-g-δ$.
3. On the second placement Y25 has phase $r-δ$ in group 16. Y26 pays F78. F80 receives from P88 at the start of group 17 plus d. Remove F's 34 and 45. This gives $Y(30)=f-g+δ$.

| Fitting assignment | First S(41) | First Y(32) | Second Y(30) | First Y / S |
|---|---:|---:|---:|---:|
| 19, δ = g = 1 | 1 | 1 | 3 | 1 |
| 17, δ = g = ½ | ½ | 1 | 2 | 2 |

### Every intermediate ratio also fits

If P and H can use fractional positions, mix the **dates** of the two fitting assignments event by event with weight $w$ on 19 and $1-w$ on 17. Use the same weight on every release. Both endpoints assign each transfer four slots, so the mixture does too. Each local gap is a weighted average of strictly positive gaps. The phase ordering and the issue blocks that trigger the correction are identical, and all the remaining date constraints are linear on this branch. Thus every $0\le w\le1$ is feasible with

$$
T=17+2w,\quad (r,s,t)=(12,13,15)+(w,w,w),\quad g=δ=(1+w)/2.
$$

The first S reply then lasts $(1+w)/2$, the first Y reply lasts 1 and the second Y reply lasts $2+w$. The first ratio covers **every value from 1 to 2** with no change in the records. This gives a family of possible readings, without asserting that it exhausts them. Even restricting to integer positions, both endpoints survive.

Changing units cannot alter the ratio. Within this family an independent measurement R of the first Y / S ratio would fix $T=15+4/R$ in these slots and predict the second Y duration $1+2/R$. Assigning each reply the same time for its single outgoing payment would put the answer into the clock. Even a successful comparison would still leave the broader equal-flight premise to test.

### A third phase reading to reserve

The family makes a prediction even if a probe misses whole turns. Call the three intervals above A (S114 to S115), B (Y29 to Y30) and C (Y25 to Y26 on the second placement). For every weight w,

$$C=B+2A.$$

Suppose the observers can transport one passive transition across all three intervals. Require the same rate in the proposed units, the same orientation and a reproducible phase zero at the first event. Let a, b and c be the unit complex responses. Multiplication adds phase, so **reserve c and predict it from the first placement alone**.

$$c=b a^2,\qquad |\hat c-\hat b\hat a^2|\le 4\epsilon.$$

Here each measured unit response has complex error at most $\epsilon$. The square contributes at most $2\epsilon$ by factorization, and the other readings contribute at most $\epsilon$ each. This test requires neither the transition frequency in hertz nor an unwrapped phase. A failure challenges the family together with the probe assumptions. A pass would still allow whole turns and other timing assignments.

For the endpoints, equality predicts $b=a$ and doubling predicts $b=a^2$. The two error bounds are $2\epsilon$ and $3\epsilon$. They cannot both hold when $|1-\hat a|>5\epsilon$. A useful control would reverse the sense of the probe and separately bound the phase change caused by the receipt and issue themselves. An issue counter would advance once in all three intervals. These books contain no independent measurement of such a transported transition. The prediction concerns a future probe on the specified releases.

Run `python3 -IBS dates.py` here. It also checks the reserved release against the independent [payment replay](read.py). The six booleans follow the order of the first table.
