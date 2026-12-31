# How long was the return at 52?

**Between 12 and 14 calibrated increments on the longest route.** Observer 52 hears 33, pays 79 and hears 79. Call the two receipts X and Y. Their interval includes handling. The listeners can place limits on one such interval even though [changing the registration delays](PEER_WEIGHT.md) moves its value. Both limits are sharp under the timing assumptions below.

This is level-indexed repair v0.1 on the bounded Level 202 q97 account, seed 1477. We use paid settings on the same settled account. The two orders of service reproduce the same journals. We assume [repeatable delays for matching histories](PEER_STEPS.md), including the entire local order since release at both ends. Two calibration purchases use a controller. The measured journeys use a single grant at 27 with no later intervention. The final law, proper time and rest mass remain open.

## 1 · What went through the clock?

The [longest single purchase](peer_carrier.json.gz) reached 207 by 68 signed transfers. Its first visit to 52 was the seventh transfer. Its return from 79 was the 33rd. In the [eighteen further purchases](peer_mix.json.gz) we used eleven intermediate routes and seven shortened combinations. On separate copies we priced three consecutive issues at the first two receipts at 12 and 52 and at the stop at 207.

| Where | Comparisons | Fresh grants with the surplus | After withdrawal | After replacement |
|---|---:|---:|---:|---:|
| 12 and 52 in flight | 76 | 2 | 3 | 2 |
| 207 at the stop | 19 | 3 | 4 | 3 |

Every withdrawal on a separate continuing copy removed all remaining payments. A replacement restored every subsequent receipt and issue. There were no payments left at the stop. These comparisons establish one transferable grant of work. Replacement leaves the identity of an individual unit undecided. The preparations provide no calibration of inertia, charge or spin.

## 2a · Why the old detector missed the longer return

On the longest journey, 79 heard 52 and 110 before paying 52. Observer 110 heard 79, 147 and 83 before paying 79. These are exactly the answers on the old eight-transfer return. The [old reader](PEER_SEPARATE.md) labels both as setting 10.

Ask each additional listener whom it heard before replying to the previous listener. Start at 79 and follow the reported payers through 110 to 83 and 147. On the other side of 147 ask 188, 184 and then 145 when their parents report them. Use only these reports to choose the calibrated route. In all seven [shortening tests](PEER_MIX_PLAN.md), 83 heard only 110. On the corresponding full routes it heard 110, 114 and 56. Both original listeners missed all seven changes.

The independent route comparison uses every signed passage. Removing the two visits through 114 and 56 saves exactly the change between the older eight-transfer path and the sixth route below. The same six signed terms cancel in each of the seven comparisons. Thus each shortening reduces the interval by 2g. All nineteen work flights matched their predicted changes, also between the receipts at 12 from 27 and 5. The measurements at 12 and 52 share that part of the journey. These tests cover the specified routes. The answers alone do not rule out other routes or tell the listeners that every pair of transfers takes g.

## 2b · Thirteen intervals with a common increment

Write \(T_n\) for the time from X to Y on route n of the [calibration plan](PEER_SCALE_PLAN.md). The route numbers specify choices of first exits. Their relation to duration has to come from the comparisons. Define \(g=T_2-T_1\). This difference equals the [previously calibrated change](PEER_STEPS.md). The following argument also works with the new calibration alone.

**Two branches share their start and finish.** Observer 221 hears 176 and 178 and pays them in that order. Start at the receipt from 176. One path goes through X and Y. The other goes through R, the first receipt at 31 from 46. Observer 16 hears 7 and 29 before paying 7. Finish both paths at that payment's receipt at 7. We never need to give the two incoming receipts at 16 the same date.

In all 24 [matched releases](peer_scale.json.gz) the signed delays from the start to X and from Y to the finish were unchanged. Call their sum C. On the other branch the first part to R depends only on setting s and the rest only on setting j. Call the two durations \(A_s\) and \(B_j\). The journals give, term by term,

\[
 C+T_{1+j+s}=A_s+B_j.
\]

For each j from 0 to 8, compare s equal to 0 and 1. This gives \(T_{j+2}-T_{j+1}=A_1-A_0=g\). For each remaining s from 2 to 4, compare j equal to 0 and 8. This gives \(T_{9+s}-T_{1+s}=B_8-B_0=8g\). Consequently all thirteen intervals satisfy

\[
 T_n=T_1+(n-1)g.
\]

Only the calibration paths enter these equalities. When the longest route faced the next shorter opposing branch, 16 heard 29, paid 7 and heard 7. In the opposite mismatch 16 heard 7, paid 7 and heard 29. Both missed the common finish.

## What bounds the first interval?

The [two shorter calibration flights](PEER_LIMIT_PLAN.md) use the same X, Y, R and finish. They start when 176 hears 137. Their common paths to X and R cancel. The path from Y to the finish has the same duration H in both. The path from R to the finish changes from S to L. The two meetings therefore give \(L-S=T_3-T_1=2g\).

Now use the shortest route at 52 on both trials. The controller acts only on a recorded receipt.

1. Fund 33. Only after Y, fund 46 on the short branch. The wait p from Y to R is positive. Then \(H=p+S\).
2. Fund 46. Only after R, fund 33 on the long branch. The wait q from R to X is positive. Then \(L=q+T_1+H\).

The [records](peer_limit.json.gz) reproduce the same paths after Y and R as on their respective calibration trials. The controller supplies the two strict orders. No estimate of either wait enters the result. Hence

\[
 2g=p+T_1+q,\qquad 0<T_1<2g,\qquad 12g<T_{13}<14g.
\]

**One control failed its prediction.** Buying both grants at the opening separated the arrivals on the short route. On the long route every journal was identical to the ordered purchase. The journals alone cannot establish that the controller waited. [Waiting for X before funding 46](peer_first_mark.json.gz) separated both arrivals as predicted in the follow-up. Neither control supplies a calibration equation.

## Why the interval cannot be narrowed from these comparisons

The [order calculation](peer_limits.py) gives each delivery an integer label k. Adjacent receipts on each timed passage have labels increasing by one. These labels only construct possible dates. They supply no measured time.

Choose any \(W\ge8\). Give a receipt in incoming slot \(i=0,1,2\) the date \(Wk+i\). At 52 add \(\sigma(W-4)\) before its first issue and subtract the same amount afterwards, with \(\sigma=1\) or \(-1\). The full local prefixes distinguish these cases, so the change preserves repeatability. For each sign the checker verifies every strict comparison at \(W=8\) and checks that its margin has nonnegative slope in W. Each block of issues fits in order after the preceding receipt and before both the next local receipt and the deliveries it funds. The supplied trigger constraints are checked separately.

In both assignments \(g=2W\). At 52 the incoming slots of X and Y are 0 and 2. Thus \(T_n=2nW+2-2\sigma(W-4)\). As W grows the ratio \(T_{13}/g\) approaches either 12 or 14 while preserving the readings. Neither endpoint is attained. This is a range over compatible clocks, with no sampling distribution or conversion to seconds. A narrower claim requires a further restriction on the response of the instruments.

## Keeping the whole paid preparation

**The limits also hold on a second instrument that keeps the earlier local journal.** The [comparison with mounting payments](PEER_MEMORY_PLAN.md) starts at the same settled q97 account. At both ends of each passage retain the word of issues and receipts during setup, the cut, the local purchases and the subsequent ordered history up to the mark. Every setup issue uses one grant. Each delivery goes to the receiver and is then parked. This still assumes repeatable delays given those records. Dependence on unrecorded conditions or earlier physical durations remains possible.

On the first attempt 110 paid 79 during setup on the ordered long route. That one extra entry at 79 changed both terms of the shortest return. [Omitting two unused settings](peer_unturned.json.gz) restored the match. The [first attempts](peer_memory.json.gz) remain in the archive. The two control launches that waited for X separated the arrivals as predicted.

The new calibration first fixes j, then subtracts the s = 0 comparison. This cancels the setup differences on the common paths even where the paths differ across j. The change to the path reaching R depends only on s. Use j from 0 to 8 at s = 1, use 0 and 8 at s = 2 and 3, and use **1 and 8** at s = 4 to keep the first exit at 31 fixed. The last subtraction gives the same rise from the sixth interval to the thirteenth as from the second to the ninth.

Turning 81 toward 54 before release gave 108 the same setup receipt as in the calibration. The 68 transfers, all five work comparisons and every withdrawal and replacement record remained identical. Only this remounted flight matched all the extended labels. The [reader](peer_memory.py) verifies both sharp limits using the first two intervals of this calibration to define its own increment. No conversion between the two clock units is required.

## Replay

Run `python -IBS peer_scale_read.py` and `python -IBS peer_limits.py` to check the pinned journals. The [independent calculation](../../../../test_clocked_target.py) cancels the equations for the longest return explicitly. With the native dependencies run the following to reproduce the seven archives under both service orders.

```sh
python -IB peer_span.py limit
python -IB peer_span.py first_mark
python -IB peer_scale.py scale
python -IB peer_scale.py carrier
python -IB peer_scale.py mix
python -IB peer_scale.py memory
python -IB peer_scale.py unturned
python -IBS peer_memory.py
```
