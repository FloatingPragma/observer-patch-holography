# Two uninterrupted turns at worker 19

**2a and 2b · Bounded Level 202 opening 1486.** The [two source accounts](../../../../../../openRSI/thermal/shells/CROSSED.md#could-each-payment-carry-a-fixed-mass) assign different local energies to a work unit. Can 19 distinguish their test preparations with the carried reports hidden? **One extra grant suffices** if admitted just after its first issue. A separate job costs five grants versus four. A matched control rules out identifying this cost with either proposed unit price at fixed conversion.

On each fresh first clearance keep route, shift and command zero, thresholds 113 and 118. Fund (3,10,8,23) as listed. Count postings from this purchase. Read only receipts (+) and issues at 19. For clarity show the outgoing door digits. A turn is three issues in order 120. Require the first two turns to have no receipt *inside* either triple. A receipt between triples is allowed. Buy this with a single batch at 19 on completion of the intake giving its first receipt. Test every offer from zero to five.

| Preparation | Grants | Unprobed receipts at (19,40) | Minimum | With four extra through issue six |
|---|---|---|---:|---|
| A | (520,520,0,0) | (156,156) | 5 | `+12012+0` |
| B | (0,0,182,858) | (156,468) | 4 | `+120+120` |
| C | (536,424,0,80) | (156,180) | 5 | `+12012+0` |
| D | (532,428,1,79) | (156,180) | 4 | `+120+120` |

A and B reproduce the original full signed books and endpoint reports at zero bid. Their entire signed words at 19 agree for offers zero through two. At three, posting five is an issue for A and a receipt for B. At five, A starts `+120120`. The timing comes from 8, the only payer of 19. On A it has paid just one door on its first visit. With this intervention the next visit pays 21 and 3. On B it has paid all three and can pay 19 again immediately.

**Change only the admission.** Give two grants on each of 19’s first two receipts. All four give two uninterrupted turns. Even the full signed books at 19 agree between A and B. Four is minimal with this flexibility. Only one receipt can occur between triples because 8 pays 19 at most once per visit and 19 must spend before receiving again. With at most two receipts through issue six, four other units are needed.

**The smallest probe.** Give one grant immediately after the first issue instead. A starts `+12`, B starts `+1+`. The extra unit exposes whether another receipt beats the next issue. Zero grants cannot separate them by this signed book. Both C and D start `+12` in this test.

**What the price excludes.** Direct proportionality between this first job cost and local unit energy would give squared B/A ratio 16/25. The two proposed values are 26/23 and 26/81. More decisively, C and D give identical endpoint totals before intervention, hence equal predicted prices under either account. Their job costs differ. This active work measurement depends on admission and preparation. Identifying the energy of the undisturbed source remains open.

[First plan](PLAN.md) · [Split](SPLIT.md) · [Later](LATER.md) · [Matched](MATCHED.md). Each local forecast precedes its corresponding native test. Calculations on the service rule informed the forecasts. All predictions passed on both priorities and both traversals, 128 native runs with 64 matched traversal pairs. These controls use a different opening and job from the [Level 0 rhythms](../README.md).

Run `python3 -IBS read.py` to check every signed byte, trigger cut and endpoint report against a separate reconstruction. Reports enter the audit only. Run `python3 -IB acquire.py` with the native dependencies to reproduce all four archives.

## Predict the active cost from two untouched books

At 3 and 8 separately let $G$ be issues minus receipts over the **unmodified** purchase through clearance. Each worker started and ended with one unit, so this is its local grant count. No credit report is needed. Compute

$$P=G_8+[G_3\ge2]+[G_3\ge4].$$

The bracket is one when true. Across the [1,331 purchases](../../../../../../openRSI/thermal/shells/CROSSED.md), the one-batch cost at 19 is **four if $P\ge3$, five otherwise**. The single grant after the first issue gives a receipt at posting three only for $P\ge4$. Thus at $P=3$ the earlier instrument **creates the return** it measures.

| $P$ | Purchases per priority | One batch | Posting three with one late grant |
|---|---:|---:|---|
| 0–2 | 16 | 5 | Issue |
| 3 | 2 | 4 | Issue |
| 4 and up | 1,313 | 4 | Receipt |

The middle cases are (4,476,1,559) and (6,854,1,179). D is a further example at that boundary and C has $P=2$.

We [published these predictions](THRESHOLD_PLAN.md) after checking a reduced recurrence and before acquiring the [native prefixes](prefixes.json.gz). Both tests passed on all 1,331 purchases under both priorities and both traversals. That makes 10,648 short runs, including repeated preparations. No independence of samples is assumed. Only the two bids were taken directly across this panel. The cost follows from the bound above and the fact that five always lets 19 pay six issues.

## Where the shortcut fails

The formula for $P$ misses returns to 3 outside this list. Write $a=G_3$ and $c=G_8$. [Before extending the native test](EXTEND.md), we predicted a correction. Add one to $P$ in any of these three disjoint cases.

* $a=1$
* $a=0$ and $c\ge3$
* $a=3$ and $c\ge2$

Call the result $Q$. Only the comparisons with 3 and 4 matter. For $a,c$ from 0 through 4 put all remaining grants of 1,040 at 10 or all at 23. The original shortcut misses the early job at $(1,2)$ and the late receipt at $(0,3),(1,3),(3,2)$ for both choices. The [50 native preparations](grid.json.gz) give exactly those eight misses. Both priorities and both traversals give **100 of 100** correct answers with $Q$, read from separate unprobed copies.

## Proof for every split of 1,040

Use [the eight local door lists and starting positions](read.py) on the same opening. A worker issues at most three units per visit, then the other side can spend the arrivals. This order is enough for the proof. The two tests use only postings at 19.

Suppose 8 pays on its first opportunity. Its first and fourth issues go to 19. Before the second opportunity, 21 cannot pay 8. It starts at collection and has received at most one payment from 8 and none from 38, which starts at collection too. Count 8's available units **across** the first two visits excluding the return from 19.

1. Worker 3 pays collection, 8, then 10. The first visit supplies $[a\ge2]$ to 8. On its visit 8 pays 19, 21, then 3. Thus 3 gets one back if $c+[a\ge2]\ge3$.
2. If $c\ge4$ both thresholds already hold. Otherwise 10 also pays 3 on its first visit whenever $a\le4$. At least 1,033 grants are at 10 and 23 together, and 23 pays 10 on its second door before 10 can spend.
3. For $a\ge5$, 3 has at least two left after its first triple. For $a=4$ the payment from 10 gives the second. Both pay 8 again. For $a=3$ it takes both returns, hence $c\ge2$. For $a=2$ three more issues would be needed to reach 8 again and only two are possible. For $a=1$ the next door is 8. For $a=0$ it takes both returns to reach 8. This gives exactly the threshold comparisons with $Q$.

If 8 starts idle, $c=0$ and $a\le1$. Its first payout will occur. Either 10 can make four payments from its original grants or 23 has enough to send 10 at least four units. Two receipts from 10 suffice for 3 to reach 8. Until 8 first pays, 3 and 21 each take at most one receipt per visit from their other neighbour and carry no surplus after spending. They can give 8 at most two units together on first contact. Neither can reach that door again on the next visit, even with a new receipt. Both comparisons with $Q$ are false.

With four grants on first receipt, 19 issues a triple and has two left. Its second door returns one to 8. Therefore 8's fourth payment reaches 19 in time for a second full triple exactly when $Q\ge3$. Otherwise 19 issues only two on its next visit. With one grant delayed until after its first issue, 19 has only paid collection. Its third posting is a receipt exactly when $Q\ge4$.

There are 188,560,841 nonnegative four-way splits. The count below is a **deduction**, obtained by weighting each $(a,c)$ by $1041-a-c$. It does not assume all splits return the same doors to their starting positions, or that 19 sees a physical energy.

| Comparisons | Splits |
|---|---:|
| Neither | 547,554 |
| Early job only | 539,241 |
| Both | 187,474,046 |

Run `python3 -IBS threshold.py` to check the original records, reconstruct each intervention and count the splits. With the native dependencies, `python3 -IB acquire.py --panel` and `python3 -IB acquire.py --extend` reproduce the two archives. Prefixes include all eight workers at the admission and the first completed intake covering the decision.
