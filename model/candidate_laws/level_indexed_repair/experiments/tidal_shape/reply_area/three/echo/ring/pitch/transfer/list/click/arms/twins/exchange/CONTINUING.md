# Four early increments predict a later correlation

**2a and 2b · Bounded Level 202, seed 1486.** Observers 8 and 23 count sponsor payments on their own books. Comparing the eight books lets them predict how the two signed currents around the ring will change after 8 buys one further unit. The prediction works even at the two thresholds where an [earlier report](LAST_ISSUE.md) could miss the phase.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-currents) · [Check](continuing.py) · [First trials](six.json.gz) · [Threshold sweep](last_issue.json.gz) · [Additional schedules](follow_up.json.gz)

## Two readings from the same payments

Keep the [six-unit preparation](SIX.md), including both priorities. At shift $s$ add $3s$ to ordinary worker thresholds and $6s$ to relay thresholds, counted in **all** receipts. For the currents alone use **sponsor** receipts, from 19 at 8 and from 40 at 23. **Add $4s$ to every sponsor ordinal below**, including both ends of each interval.

At either relay take cut $k$ just before the first issue following the intake containing sponsor receipt $k$. Include the intake. Match payments by sender, receiver and ordinal. Trace local order and matches backwards to collect the signed past of the cut. Each issue counts once, however many paths reach it. As on the [stopped copies](../../lattice/complement/CIRCULATION.md), count +1 for an issue to the next worker around 8, 21, 38, 23, 10, 3, −1 to the previous worker and zero otherwise. Here the sponsors keep paying.

For relay $h$ let $J_h(k)$ be the change in this total from cut $k$ to $k+1$. Pair equal sponsor ordinals. The two pasts can overlap. No simultaneity or equal elapsed times are assumed. Reversing the ring negates both currents and preserves all three products.

## Prediction

Read the two mean squares on increments **49–52**, using cuts 49 through 53. Use just this pair and whether 8 buys the extra unit to predict the mean squares and mean product on increments **85–104**, through cut 105. The first column identifies the preparation afterwards.

| Preparation | Early squares at 8, 23 | Later squares at 8, 23 with purchase | Later product with purchase |
|---|---|---|---|
| Direct hold | 2, ½ | 2, ½ | −1 |
| Direct switch | 0, 1 | ½, 1 | −½ |
| Via 3 hold | 0, ½ | 0, 5/2 | 0 |
| Via 3 switch | ½, 0 | 9/2, 1 | 0 |

A nonzero early square at 8 also identifies gap one at 10 on receipt $54+3s$. Zero identifies gap three. **Omit the extra unit** on the 40 matched controls. The two squares keep their early values and the product is ½ for direct hold and zero otherwise. Every predicted triple differs from the corresponding paid result.

The first 120 settings supplied the table. Starting at 45 included a transient on switches via 3. Using 49–68 instead, the two early squares and three later moments passed on all 288 settings of the threshold sweep. An order check then found that on 48 of them, even cut 68's following issue at 23 was outside the signed past of the first issue after the extra purchase at 8. Shortening the predictor to four increments keeps its values. On all 496 paid settings the issues following both early cuts 53 precede that issue at 8, which precedes both late cuts.

The shortened rule and the signed four-entry patterns repeated five times in each window passed on **128 further settings**. These used shifts 1, 5, 12, 18 at base thresholds 110, 114, 115, 116 plus $6s$, with both routes, commands and priorities. The settings are related deterministic trials of one opening. These comparisons use pooled records, without assuming either relay receives a complete transcript in real time.

**Retrospective limits.** Across all 536 settings the early patterns hold on increments 46–70, with 134 misses at 45 and 16 at 71. Through 66 the following issues at both end cuts always precede the probe issue where present. The later patterns hold from 81 to the last paired increment $198-4s$ (actual sponsor ordinal 198). At 80 there are 58 misses.

## How far from a positive transfer?

For each relay separately use the two 20-entry windows 49–68 and 85–104. On the first 16 origins compute centered covariances $C_0,\ldots,C_4$ without wrapping. The four-entry repeats have mean zero. Put $a=C_0=C_4$, $m=\min(C_1,C_2,C_3)$.

For **any** stationary scalar reading repeating after four samples, the least possible maximum absolute covariance error on lags 1 through 4 from a positive self-adjoint contraction is

$$
\delta=(a-m)/2.
$$

Indeed $D_k=\langle v,T^kv\rangle$ for $0\le T\le I$ cannot increase from the minimizing lag to lag four. Thus $2\delta\ge a-m$. To attain equality with the same marginal, choose once whether to freeze a draw forever or sample independently at every step. Freeze with probability $(a+m)/(2a)$ for $a>0$, in $[0,1]$ by Cauchy–Schwarz. The transfer on this enlarged space is a projection, identity on the frozen branch and averaging on the other. Its positive-lag covariances all equal $(a+m)/2$. Zero variance is trivial.

Here $C_0+C_1+C_2+C_3=0$, so $\delta/a\ge 2/3$ for every varying word. Among 1,588 such windows the ratio is 1 on 824, 3/4 on 640 and 19/20 on 124. This sharpens the [earlier periodicity test](WAVE.md) for an instantaneous stationary transfer at this spacing. It bounds error in matching these exact correlations. It gives no detector noise estimate and excludes no process merely for producing one finite path. Periodic routing with memory fits. A field interpretation, proper-time scale and mode energy remain open.

Run `python3 -IBS continuing.py` here. With simulator dependencies use `python3 -IB continuing.py --native` to reacquire all three panels in both traversals.
