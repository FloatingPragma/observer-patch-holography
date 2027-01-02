# Six pilot marks on 19's payment record

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** A proposed clock passes a fifth-date prediction on all 704 settings of the [pulse comparison](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md). On every one of the 176 bright settings the gap ending at the sixth mark is **one instead of the predicted one third**. All 528 controls give the predicted one. The discrepancy can be found entirely in 19's record once the source has been tagged at 23.

This is a test of possible readings of an existing **supported** observer's book under the [free-clock hypothesis](FREE.md). It uses the fitted pilot phases. No independent proper clock or freely moving probe was recorded. The test excludes the proposed calibration under the assumptions below. It cannot decide whether a physical pulse was present.

[Exact replay](five.py) · [Three probes](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/THREE_PROBES.md) · [Uneven schedules](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/PREDICTION.md) · [Reference law](../../SPEC.md)

## One source tag and six local marks

Keep 19 and 40 registered. Each has the supplied 600-unit purchase. Use the same opening, route, command, priority, shift $s$ and three later pairs of purchases as in the cited experiments. A turn at 19 is three issues. Measure the first response in each trial.

* At 23, after receipt $117+6s$, look for one issue to 40 followed by three arrivals. Write $z=1$ for this pattern and zero otherwise. This reading uses no report from 19.
* At 10, the relative timing bin of the two trains by receipt $54+3s$ and the first choice at 23 predict $z$ by the [three-mode comparison](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md#the-quantum-description-of-the-phase-readings). Only the gap-one preparation with read selected is bright. The bit is a response. The identification of a bright response with nonzero stress and of a control with zero stress is an additional hypothesis.
* At 19 put $K=42+2s$, $T=82+4s$. Take the cuts immediately before the first issues of turns $T-3+2i$, for $i=0,\ldots,5$. In [the fitted chart](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/PREDICTION.md#what-is-fixed) each sponsor issues a triple every four chart units. Thus these six marks have equal pilot phase spacings, corresponding to eight chart units each. This assumes that fitted phase convention. The ordinal of a receipt alone does not give these spacings.

Count completed turns $t$, local receipts $r$ and the latest count $m$ carried from 40. At the six cuts the records give

| Reading relative to the indicated origin | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| $t-T$ | −4 | −2 | 0 | 2 | 4 | 6 |
| $r-K$ | −2 | −1 | 0 | 1 | 2 | 3 |
| $m-(K-2)$ | −2 | 0 | $z$ | 2 | 2 | 4 |
| Spendable stock relative to the first mark | 0 | −5 | −10 | −15 | −20 | −25 |

The stock including the resident is $601+r-3t$. Each interval contains six issues and one receipt. In 448 settings the six receipts in this table arrive after $T+(-4,-2,0,2,4,6)$ turns respectively. In 256 they arrive after $T+(-4,-2,0,2,3,5)$. The earlier arrival in the last two positions is why we use first-issue marks throughout. Equally spaced **receipt** events in the fit give all six marks only in the first group.

## What distinguishes a bright trial from its control?

Pair each bright trial with a control at the same priority, shift, route and spacing. Use two comparisons.

1. Keep the command and the phase preparation. Change the first choice at 23 to blank. On 160 pairs only the first choice changes. On the other 16 the available settings are 100 and 011, so both later choices also change. Only 23's list of later grant positions and amounts differs between the local grant lists. The reported counts at 19 differ only at receipt $K$ for the 160 pairs. On the 16 they also differ at $K+2n$ and $K+4n$ for $n=5,6$, both later than the six cuts.
2. Keep all three choices including the first read. Flip the command, changing the phase at 10 to gap three. The logged grant lists at 10, 3 and 23 differ. The report at $K$ changes in all 176 pairs. Other differences in this report stream, when present, begin no earlier than $K+4$.

In both comparisons the entire signed issue and receipt words agree at **19, 8, 21, 38 and 40**. They differ at **23, 10 and 3**. At 40 the carried counts and the digest of its full journal agree as well. At 19 the full journal digests differ. Its current report at the six cuts differs only at mark two. A reader retaining the past reports can still see the difference later. Equality of the signed words by itself therefore does not establish equality of everything available at 19.

In particular neither the position of a receipt nor 19's cumulative ledger distinguishes a pair. All three separate stops of 19 agree in stop position, outgoing word and refusal. At the first, just after receipt $K$, it can send $396-10s$ further units alone. No claim about a free motion follows from counting those issues.

## Testing dates

For strictly increasing readings let $d_i$ be the gap from mark $i$ to $i+1$ and write
$$
 R_j=(1+d_{j+1}/d_j)(1+d_{j+1}/d_{j+2}).
$$
In the [free-clock geometry](FREE.md) the blank with zero profile has $R_j=4$. A nonnegative profile has $R_j\ge4$, strictly greater if positive over part of the window of nonzero length. Use this prediction only if the proposed free description covers the whole window in question.

**Fixed increments.** For any additive clock $\alpha t+\beta r+\gamma m$ let $d=2\alpha+\beta$. Its first four gaps are $d+2\gamma,d+z\gamma,d+(2-z)\gamma,d$. Require all gaps positive.

| Source | $R_0$ | $R_1$ |
|---|---:|---:|
| $z=0$ | $4(d+\gamma)^2/(d+2\gamma)^2$ | $4(d+\gamma)^2/d^2$ |
| $z=1$ | $4-2\gamma/(d+2\gamma)$ | $4+2\gamma/d$ |

For every nonzero $\gamma$ one reading falls below four. For $\gamma=0$ both are four even on bright trials. Counting issue positions or stock with fixed weights adds no new freedom here.

**Nonlinear dates at the cuts.** A function of current $t,r,m$, stock and the signed word so far has identical inputs on a matched pair at marks 0, 1, 3 and 4. For fixed dates there, raising date two strictly raises $R_0$ and lowers $R_1$. Lowering it reverses both changes. Thus neither can rise above the blank without the other falling below it. A separate positive affine conversion on either trial leaves this test unchanged.

**Nonlinear increments accumulated over intervals.** Allow a repeatable rule for the duration of each interval, using the signed word within it, the current counts including the latest report at its start, and the reports and grants within it. It may use the position of the receipt. Accumulate the durations to obtain dates. In particular the middle intervals can leave a permanent offset. Require that older differing reports have no further effect on an increment once its specified inputs agree.

Write $a_i=d_i^{\rm bright}/d_i^{\rm control}$. Intervals 0, 3 and 4 have identical inputs across the pair, so $a_0=a_3=a_4$, allowing an overall change of units. If each $R_j$ on the bright trial is at least its control value, the last comparison $j=2$ forces $a_2\le a_3$. Then $j=1$ forces $a_1\le a_2$, since otherwise both factors would decrease. At $j=0$ the second factor cannot increase, so $a_1\ge a_0$. Hence all five ratios are equal. There is no strict rise in any window. A clock with a memory of earlier reports that changes later increments is a different proposal.

## Why reserve a sixth reading?

For a control on this last test, count one per interval and add one if the latest reported count from 40 advanced by exactly one. This is a constructed score using the response, with no claim of an independent standard. It gives gaps $1,1,1,1,1$ on the controls and $1,2,2,1,1$ on the bright trials. For a constant profile the [fifth-date rule](FREE.md) predicts a further gap from the three preceding gaps $a,b,c$ by
$$
 \frac{ac^2}{b(a+b)-ac}.
$$
The fourth gap is one in both cases, as predicted. On the bright trials $R_0=R_1=6$. The predicted fifth gap is $1/3$ and the observed score gives one. Hence $R_2=3$, below even the variable nonnegative-profile bound. This test uses an additional pilot interval beyond the first five marks. The profile and geodesic assumptions must extend to that interval for the comparison to apply.

## How far back would the counter have to look?

On the 160 matched first-choice changes, also take dates just before the first issues of turns $T-5,T-4,T-3$ and of turns 199 and 200. Match the pilot phase labels across each pair. This **extends** the phase convention to the end of the record. Suppose the proposed readings measure supported or free time in the [ordered profiles](FREE.md#three-matched-intervals), with a strict excess somewhere between those outer marks.

Consider a repeatable duration rule that can use the entire signed word to date, stock, prior purchases, the **last $L$ counts from 40** at the start of each interval and all new local entries and reports in that interval. Exclude any other carry from older counts. Its first two durations agree across the pair because both intervals end before receipt $K$. By the last start, 19 has received 101 reports. No new one enters before the last end. If $L\le101-K$ this duration also agrees, up to the same overall change of units. The three-interval result forbids it.

| Shift $s$ | Pairs | Earliest differing receipt $K$ | Necessary $L\ge102-K$ |
|---:|---:|---:|---:|
| 0 | 48 | 42 | 60 |
| 3 | 32 | 48 | 54 |
| 7 | 48 | 56 | 46 |
| 11 | 32 | 64 | 38 |

One such window used throughout therefore needs at least 60 reports. This is a bound on recency for this reader. A single retained bit could distinguish the pair indefinitely. The argument gives no lower bound of 60 on the number of memory states. Nor does it apply if the proposed profile first differs after the final mark, changes order, or if the phase tags drift between the two settings.

Run `python3 -IBS five.py`. The replay checks the archive digests via the original readers, the tag at 23, the relative phase at 10, both controls and the six dates. The choices of marks, counter and holdouts are retrospective. The 704 settings use a common periodic opening. They provide no independent sample of physical clock rates.
