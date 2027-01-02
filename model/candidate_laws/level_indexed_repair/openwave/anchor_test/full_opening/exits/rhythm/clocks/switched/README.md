# One moved grant changes a repeating rate at fixed total fuel

**2a and 2b · OW-03 and OW-26/27.** On the 1744 opening observer 18 can cover every payment from 11 and still predict how many credits 11 will record in a repeated interval. Two named streams at 18 suffice. Moving a single batch among four donors changes the ratio of their counts. Doubling it at the same place leaves the early comparison unchanged but changes the totals by clearance.

[Native signed pages](books.json.gz) · [Acquire](acquire.py) · [Replay](read.py) · [Complete discharge](whole.py) · [Full totals and signed book digests](totals.json)

[Three original payments](THREE.md) · [Equal counts on different placements](CROSSING.md) · [A clock with one bit of memory](ONE_BIT.md) · [Two carried reports on another supply](../rays/README.md)

## A prediction from two payers

Take the settled complete Level 0 opening with seed 1744, placement 1 and stock four. In one batch give 2,199 units each to 0, 10, 12, 14, 16, 17, 22, 24 and a ninth worker x. Add nothing later. Compare the two intake priorities separately. This is a new preparation on the [same law](../../../../../../../SPEC.md). It differs from the [two loaded sites](../../frequency/README.md) and the [gap test](../PHASES.md).

At 18 number receipts from 17 starting at one. Take three consecutive blocks from receipt 13 to 253, 253 to 493 and 493 to 733. Include the first marker of each block and exclude the last. At 11 do the same with receipts from 0. Let $h=240$. At 18 count n receipts from 31 in the block. Now predict a total credits at 11 and b issues at 18.

$$
8a=3(7h+n),\qquad 8b=3(5h+3n).
$$

The predictions from a calculation of local payouts preceded native acquisition. Both traversal orders gave the same signed pages in each priority. All three blocks on each of the 16 runs agreed. These are deterministic checks.

| x | n at 18 | a at 11 | b at 18 | a/b | 11 to 18 payments per block |
|---:|---:|---:|---:|---:|---:|
| 15 | 176 | 696 | 648 | 29/27 | 232 |
| 35 | 192 | 702 | 666 | 39/37 | 234 |
| 28 | 200 | 705 | 675 | 47/45 | 235 |
| 31 | 240 | 720 | 720 | 1 | 240 |

**Match the same original.** After the forecast uncover the 11 to 18 payments. Number them from release. If the last column is m, use payment 25, then $25+m$, then $25+2m$. On the sender's book cut at issue, on the receiver's at receipt. With the same inclusion convention the full local words between successive cuts repeat at each end. Each block gives the same a and b as above. This control uses the shared payments to check the alignment. The initial prediction only uses 17 and 31. The direct matches establish causal order and correspondence. A payment may still take time to arrive.

## Why the comparison works

Remove the funded workers and the collector from the contact graph. Consider the component containing 11 and 18. Every funded worker can pay all three doors for at least 733 visits even ignoring replenishment. Thus every boundary contact into the component supplies one unit at each such intake. The collector sends none. At fixed priority the interior hands and surplus determine the next payments and the ordered list of receipts. Induction gives the entire interior signed record without using any further exterior data. Funding every other exterior worker preserves those records. The replay checks this too.

After twelve visits per worker the interior hands and surplus return every 240 more through the tested interval. The alternating lane returns as well. Thus the interior signed books repeat, including payer and door. A full block cut at a different fixed phase is a rotation. This proof uses service order to verify the mechanism. Only the local markers define what observers count. The instrument retains no embedded sender clock payloads. At 17 the outgoing stream repeats with 720 issues between corresponding markers, but the three complete signed words **all differ**.

Let p and q count issues per door at 11 and 18. Hands return, so all three doors have equal counts at each. Surplus returns, so issues equal receipts. Workers 0 and 14 each pay h to 11 and 17 pays h to 18. Therefore

$$
a=3p=2h+q,\qquad b=3q=p+h+n .
$$

Elimination gives the forecast. The ratio $(7+n/h)/(5+3n/h)$ decreases strictly with the local reading $n/h$. The proof uses no elapsed time.

## Three controls on what the source means

**Changing the schedule.** The law alternates the lanes, visiting every sender on the active side. Traversal order within each lane has no effect here. Reversing the initial lane in a separate replay preserves the four readings. As an external control for x = 31, let 17 be served twice as often as 31 by withholding every second visit to 31. Then n falls to 120. The same observer rule gives a = 675 and b = 585. The balance still predicts both. The grant alone would give the wrong answer if the schedule changed. This control lies outside the registered alternation.

**Changing the amount.** At x = 31 double only that grant to 4,398. The complete signed pages of all 38 workers through the measured window are identical under the same priority. Full service at a loaded boundary is already saturated. At fixed loaded sites extra stock can extend the duration of that regime. It cannot change the interior forecast during it.

More generally consider a repeating regime with no fresh grants, with all hands and all non-donor balances returning. Once a worker has zero surplus after service, it receives at most three before its next visit and spends them all. Thus a donor sustaining net loss on repeated copies pays three every visit while its reserve lasts. Divide each door count by the number of visits in a complete period. The result is one at such donors and zero at collection. Elsewhere it is the mean of the three neighbours by balance. The maximum principle gives uniqueness on every connected component meeting the boundary. An exact repeat of all stocks including the donors would allow no net loss to collection. On this connected graph without fresh inputs that would force zero payments. The repeat here consumes fuel.

**Discharge to clearance.** Keep every payment from grant through clearance, including the transient and the tail. Credits at 11 and issues at 18 now give these totals. Both priorities and both traversal directions agree. A separate replay routing one unit at a time to collection reproduces the issue totals at every worker.

| x | Extra stock at x | 11 credits | 18 issues |
|---:|---:|---:|---:|
| 15 | 2,199 | 19,872 | 17,810 |
| 35 | 2,199 | 19,155 | 17,120 |
| 28 | 2,199 | 19,709 | 17,949 |
| 31 | 2,199 | 20,110 | 18,928 |
| 31 | 4,398 | 22,177 | 21,874 |

## Which clock hypothesis survives?

Use 17's own outgoing marker to 18 with the same ordinals 13, 253, 493, 733. Count $c=720$ issues in each block. Across the four placements $3a-b=2c$, and a/b varies. The three columns a,b,c have rank two. Their **squares have rank three on any three placements**. Divide each row by $c^2$. The columns are now the values of $t^2,(3t-2)^2,1$ at the distinct $t=a/c$. These are independent quadratics. The exact reader also checks all four minors.

Suppose a stationary description requires rank at most two for the three **squared durations** on matched exposures. This excludes durations proportional to the measured counts with fixed gains per worker, even allowing an arbitrary common multiplier on each placement. Squared durations proportional to counts pass this rank test. The signed records alone do not establish either identification or equal exposure at separated observers. No rank claim is made for arbitrary exterior workers.

For an independent check compare the duration ratio at 11 and 18 on x = 15 with the same ratio on x = 31, with fixed local oscillator calibrations and validated cuts. The linear duration rule predicts 29/27 for this double ratio. The square-root rule predicts $\sqrt{29/27}$. A phase measurement must account for missed cycles. A rank result alone supplies neither that measurement nor an inference of gravity.

Run **python3 -IBS read.py** for the offline replay. With the model environment run **python3 -IB acquire.py** and **python3 -IB whole.py** for native verification. The first archive covers the opening and the early windows. The totals file contains 38 outgoing counts and a digest of all signed pages for each full discharge in each priority.
