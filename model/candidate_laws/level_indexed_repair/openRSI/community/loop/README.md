# One answer changes which observer can predict more

**2a and 2b · One free release with a loop, bounded Level 202.** Observer 0 counts arrivals from 7. At each agreed cut, withhold the last numbered door of observer 25 or 8 and predict it from other reports. Use mean logarithmic loss in nats under the exact frequencies of one circuit. A smaller number means a better forecast. This tests what can be inferred about a withheld record. It gives no advance knowledge of an incoming payment.

| Information available to the predictor | At 25 | At 8 |
|---|---:|---:|
| Three neighbours' last numbered doors | 0.733973826 | 0.733453068 |
| Also the best fixed yes/no question about 0's last door | 0.733526118 | 0.733453068 |
| Instead let the neighbours choose the question at 0 | 0.733153026 | 0.733453068 |
| All fourteen other doors | 0.728035583 | 0.733453068 |

**One answer reverses the order.** Check whether the first neighbour last paid the centre. That fact is already in the three reports. If it did, ask observer 0 whether it last paid 3. Otherwise ask whether it last paid 5. Use neighbour orders (10, 12, 42) at 25 and (3, 19, 21) at 8. For each fixed neighbour report and answer, all remaining possibilities at 0 give exactly the same conditional distribution of the withheld door. The check cross-multiplies the integer counts. So one adaptive answer carries all the information in 0's door for this task. A request to 0 may have to specify which question to answer.

The three fixed nonconstant binary partitions at 0 give 0.733526118, 0.733527931 and 0.733635688 at 25. Even the whole door at 3 or 5 gives 0.733630654 or 0.733600992. On a hanging tree, given the attachment's last door, the number of legal branch completions factors out of the relative weights for the centre. These attachments are among the three neighbours or the stations just tested. So no fixed binary message about **one** additional core station's last door suffices. A fixed joint question about two stations does work. Asking whether both $0\to5$ and $5\to12$ occurred gives 0.733022234. These comparisons leave 8 unchanged.

All decimals above are rounded down to nine places. [The reader](read.py) reduces each integer logarithm to at most 20 copies of $\ln2$ and one log on $[1,2]$. At $x=(u-1)/(u+1)$ it takes $2\sum_{j=1,3,\ldots,31}x^j/j$ for $\ln u$. The omitted tail is below $3/3^{33}$. With one downward rounding per integer log at $10^{-15}$, the conditional entropy error is below $10^{-12}$. Both ends of each interval give the displayed digits.

## Why the choice matters

Mark a contact if either end paid the other last. With $N=1\,566\,624$ equally weighted comparisons the two readings are

| Centre | All three marked, $NV$ | Sum over the three marked pairs, $NQ$ | Extra exclusions |
|---|---:|---:|---:|
| 25 | 242,208 | 1,478,112 | 14,080 |
| 8 | 242,208 | 1,481,250 | 0 |

[Separate work purchases](PATHS.md) give the same $V=\det G$ and $Q=\operatorname{tr}\operatorname{cof}G$ for each centre as the respective counts divided by $N$. They also predict which contact a path will use, including the mixed minors. The [registered ellipsoids](../../../experiments/tidal_shape/reply_area/three/SURFACE.md) consequently have equal work volume and strictly **less** area at 25. The work survey and its calibration are identical in all four information tests.

At a cut with $s$ marked contacts, $s-1$ neighbours point inward. The centre cannot pay those neighbours back, leaving $k=4-s$ immediate choices. The mean of $\ln k$ is
$$
F=\ln3+V\ln(9/8)-Q\ln(3/2).
$$
This bounds the entropy given the immediate reports. For the full exterior the true number $m$ of choices excludes any neighbour whose chain of last issues reaches the centre. Every allowed choice occurs once for each such exterior, by the [complete census](PATHS.md). The exact full entropy is $F-\mathbb E\ln(k/m)$.

At 8 no extra path can return. At 25 an extra return requires one of
$$
10\to3\to0\to5\to12\to25,\qquad
12\to5\to0\to3\to10\to25.
$$
Each occurs 7,040 times. These are exactly the cuts where $k=2$ and $m=1$. The neighbours know which obstruction is possible. Reading whether **either entire chain** holds recovers the full entropy. This last bit needs several observers. The answer from 0 alone identifies just part of the information.

In particular
$$
N(H_{\rm full,25}-H_{\rm full,8})=3138\ln(3/2)-14080\ln2<0.
$$
The full entropy and the work area both decrease. No positive $\eta$ gives equal endpoint values of $H_{\rm full}+\eta A$. A two-endpoint fit to a common level needs absolute errors adding to at least $0.005417485+\eta(A_8-A_{25})$ nats. The neighbour-only comparison passes the sign test for a positive coefficient. It leaves saturation and local stationarity open.

## Which entropy enters the proof?

The [finite stock proposition](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2344-L2354) uses $S=H(U)$ for the chosen inside report $U$ and $K$ for the mean logarithm of its number of exterior completions. In this uniform census $S+K=\ln N$. For the centre alone, $S$ is its unconditional entropy. Taking all fourteen other doors as $U$ instead puts $H_{\rm full}$ in **$K$**. The sign comparison above tests using the conditional as $S$. One must independently justify which information the physical comparison retains, which region it represents and what fixes its area.

A control separates the readings even at first order. In the [chart](PATHS.md), let positions 1 through 6 last pay positions 0, 1, 12, 3, 4, 7 respectively. Positions 7 through 14 use their first listed exit. Compare position 0 last paying 5 or 15. Both lists occur. The two local panels, including the withheld doors, are identical. At position 3 the first exterior permits payment only to 12. The second permits 2 and 12. The reader checks membership of all six alternatives in the actual census.

Transfer a sufficiently small probability $t$ from the first list to the second. Both signs are possible. At uniformity the derivative of the full conditional entropy is $\ln 2$, since each list contributes its weight derivative times the log of its menu size. The local conditional entropy and every contact incidence at either centre stay fixed. Thus a calibration from these incidences misses this derivative **if** the variation is admitted. Equal counting on the measured circuit itself excludes that reweighting.

The [stationarity theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L37-L52) needs an attained ceiling along a two-sided differentiable family at fixed volume. Two sites alone supply no such family. Neither choice of conditional entropy establishes the [quantum first law](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2833-L2860). The missing comparison is an independently specified detector with its information restrictions and a range or normal measured outside the work calibration on those same releases.

## Replay

Run `python3 -IBS read.py` here with Python 3.10 or later. It uses [the opening tapes](reports.gz) and [the chart and signed counts](orders.json). With the reference engine environment, NumPy and a C compiler, run `python3 -IB acquire.py` for both native traversals. It compares every retained byte and all fork counts. The optional `--record` only creates fresh files. [Preparation, proof and controls](PATHS.md)
