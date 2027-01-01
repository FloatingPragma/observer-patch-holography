# A purchase predicts four freely running receipt clocks

**2a and 2b · OPH-09 and OW-27.** P (8) counts incoming payments from S (19 or 21). At a measured period the observers compare how many receipts P, A (3), X (0) and Y (7) have recorded. A passive neighbour of 18 changes the predicted ratios. One earlier purchase at P gives all four predictions. On fresh free releases the signed words themselves repeat six times.

[Predictions and timing of the tests](PLAN.md) · [Earlier branch survey](../branch/README.md) · [First releases](free.json.gz) · [Shorter controls](short.json.gz) · [Reader](read.py)

## What the observers compare

Use the two bounded Level 202 preparations at seed 1477, both intake priorities, one resident per worker and an opening excess only at S. Each release settles without later grants. On copies after the 300-unit release the earlier survey bought $m$ extra units at P and recorded $T_i$ full turns at worker $i$. Keep those numbers fixed.

For a free opening increase the excess at S by $m$ above 300. Compare each worker’s book after clearance to its book on the smaller release. One pilot mark is an S receipt at P. Every receipt advances its owner’s clock.

| Layout | $m$ | Additional pilot marks | P receipts | A receipts | X receipts | Y receipts |
|---|---:|---:|---:|---:|---:|---:|
| Original | 5,894 | 2,253 | 2,595 | 1,026 | 483 | 216 |
| With 35 | 29,778 | 11,383 | 13,113 | 5,190 | 2,457 | 1,128 |

All values are increments. Y records $72/751$ versus $1128/11383$ receipts per pilot mark averaged over one block. Each observer may use a different unit. Their conversion ratios compose since each comes from the same block of matched records. No watcher has to assign a time to an unseen service.

We first predicted the counts for increments $3m$ and $6m$. On inspection, the longer books contained the entire 300-unit book followed by six copies of a shorter word at every station. The [second test](PLAN.md#a-shorter-test-after-these-releases) then confirmed that $m$ alone adds exactly one of these words. Starting instead at 600, the same increment adds one cyclic rotation of each word. At P the counts of S receipts and of issues through any one door are coprime (2,253 and 865 or 11,383 and 4,371). Hence P’s word cannot itself consist of repeated shorter words.

One unit below the $m$ or $3m$ increase, S omits its last payment to collection and fails to restore its next door. **Every other worker has the same book** as at the full increase. An exact return of P’s word therefore gives no certificate of S’s final door. Both controls hold for both payers and priorities. The preparations share records and are deterministic.

## Why the count prediction works

Let $L$ be three times the identity minus working adjacency. Full turns at all three doors and the recorded balances imply $LT=m e_P$. S has P as its sole working neighbour. Thus $L e_S=3 e_S-e_P$. Put $g=T+m e_S$. Then $Lg=3m e_S$. Every entry of $g$ is positive and divisible by three on the measured columns. Increasing the opening excess at S by $m$ therefore admits a candidate with $g_i$ additional issues at each worker. These add whole turns. Each non-S worker receives $g_i$ additional payments, and P receives $g_S/3$ of its additional payments from S.

Why must the release take those counts? Add $g$ to the smaller release’s issue counts. These candidate counts balance the larger opening exactly, with each worker retaining one resident. A first excess issue beyond the candidate would require more incoming payments than allowed by the other candidates’ prefixes. If clearance stopped short, the unused suffixes would have to balance at every worker. They could have no exits to collection. Following their last issues would yield a cycle. But the last doors equal those on the smaller clearance, where each worker issued and all last-issue paths end at collection. The reader checks this on the 300 and 600 openings. This argument proves counts, even with overlapping trips. Ordered repetition is a separate test on the signed books.

## A finite prediction between complete turns

Remove S from the matrix $L$ and call the inverse of this principal submatrix $M$. Write $H=L^{-1}$. Its columns at the four buyers come directly from their separate turn surveys divided by $m$. Eliminating the leaf gives, for $i,k$ other than S,

$$M_{ik}=H_{ik}-\frac{H_{iP}H_{Pk}}{3+H_{PP}}.$$

The reader checks the four positive rows against the unit balances. In particular $3M_{iP}=3g_i/g_S$. On **any** cleared release with only S funded, let $f$ be observed pilot marks and let $q_j$ count all receipts at $j$ other than S. Put $e_{jk}=3n_{jk}-q_j$ where $n_{jk}$ counts payments through one door from $j$ to $k$. Since the doors turn cyclically and $j$ spends exactly $q_j$ units, $|e_{jk}|\le2$. Counting all arrivals gives

$$q_i=3M_{iP} f +\sum_{j\ne S}\sum_{k\sim j,\ k\ne S} M_{ik}e_{jk}.$$

Each $k$ has at most three payers. The absolute error is bounded by $6\sum_k M_{ik}$. Even without knowing which door came first this gives a disjoint prediction at Y. The earlier 24,000-unit cases motivated this check.

| Layout | Pilot reading $f$ | Y error bound, rounded up | Predicted Y count | Y book |
|---|---:|---:|---:|---:|
| Original | 9,174 | 10.697 | 869–890 | 880 |
| With 35 | 9,175 | 11.921 | 898–921 | 909 |

A sharper sum uses the three weights $w_k=M_{ik}$ on each worker’s doors, giving outlets and S zero weight. The contribution of worker $j$ is zero, $3w_k-\sum w$ or its negative, according to the incomplete turn. Sum the largest absolute value over doors at each worker. This separates X’s counts too at either pilot reading. The bounds hold on all 64 fresh releases including the halfway controls. They apply to **clearances**. A live cut carrying outstanding stock would require the corresponding stock term.

This predicts a change in the relative numbers of local ticks and a common repetition in the four books. Reading the rate as gravitational time dilation would additionally require a transferable physical oscillator, the same independently weighed source and a calibrated propagation comparison. The altered neighbour also changes traffic and the choice of routes. No claim of a metric delay follows here.

Run `python3 -IBS read.py` here to check the records and finite implications. Run `python3 -IB acquire.py` in the repository environment to reproduce all 64 free releases in both traversals.
