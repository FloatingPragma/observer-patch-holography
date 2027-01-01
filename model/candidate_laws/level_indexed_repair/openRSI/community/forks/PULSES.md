# Observer 38 predicts a receipt at 64

**2a and 2b · A sequential test of the twelve reports.** On the [same deposit and signed books](README.md), 38 can predict when a particular return from 1 to 64 will shorten a sequence of replies from 33. Observer 33 can make the same prediction independently. Every one of **216** such returns has a distinct witness on each clock. Removing 1 precludes them on all six cycles. The [matched census](README.md#what-64-can-predict) alone misses this difference.

[Replay](pulses.py) · [Signed books](doors.gz) · [Turn theorem](THEOREM.md) · [Law](../../../SPEC.md)

## Two independent clocks

Use the Level 2 seed 1492 release with 14,000,000 extra units at 58 and entrances at 56. A cleared trip and one resident per worker make each receipt fund one issue. Match each payment $A_i$ from 33 to 38 with its receipt $C_i$ by directed ordinal. Write $U_i$ for the receipt at 33 that funded $A_i$.

From just after $A_i$ through $A_{i+1}$, 33 pays 0, 96 and 38 in that order. It reads $x_i,y_i$ as one for a receipt in the turn from 96 or 0 respectively, zero otherwise. Each can answer once. The number of receipts from 38 is $m_i=3-x_i-y_i$. Observer 38 independently reads **the same integer** by counting receipt gaps from $C_i$ to $C_{i+1}$ and dividing by three. Indeed 38 calls 33 once every three receipts, and a successful call makes the next receipt at 38 come from 33.

Take 18 turns. Observer 33 reads 54 receipt gaps between the two $U$ endpoints. With $X,Y$ the sums of its two bits over these turns, 33 predicts that 38 reads
$$
 q = 3(54-X-Y)
$$
between the corresponding $C$ endpoints. On every recurrent phase without 1, $X=7$ and $Y$ is 6 or 7. With 1, $X$ can also reach **8**. A reading of 117 at 38 certifies this. A reading of 120 needs the individual gaps.

## Which receipt at 64?

A turn at any worker runs between successive payments to its parent. Read all distances here in counts of parent calls. A turn takes three calls less one for each child that answered.

* Between two successive replies of 64 to 129 there are three calls from 129, reduced to two exactly when 1 answers 64 in that turn.
* In three turns at 129, leaf 134 always answers once. At most two replies from 64 fit, with equality precisely at the first and last calls to 64 separated by the reduced gap above. Thus three turns take at least six calls from 96.
* In seven turns at 96, at most four replies from 129 fit. Equality requires them at the two ends with two in between, by the six-call bound. A fifth cannot fit because every further turn takes a positive number of calls. Thus seven turns require at least 17 calls from 33.
* Eight replies from 96 in 18 turns at 33 force equality throughout. Use the first and last of these replies as endpoints at 96, then the first and last enclosed replies from 129 as endpoints at 129, then likewise at 64. A single receipt from 1 lies inside the resulting turn at 64.

Conversely each such receipt shortens one gap to two at 64. Its endpoints specify three turns at 129, hence the four replies in seven turns at 96 and the eight in 18 turns at 33. This gives a bijection on the cycle. The event is the **aligned** reply just defined. A negative test leaves other alignments possible. The nesting uses payments and their triggering calls. The reply at 64 is later in the causal order than $C_i$, since 33 must await a fresh call from 38 before the first of the 18 turns.

## Forecast before the first call

Construct the lookup from the door lists alone. At a leaf the reply cycle is 001 up to rotation. A collector always gives zero. Pair the child cycles of lengths $a,b$ for $\operatorname{lcm}(a,b)$ turns, taking one relative offset per residue modulo $\gcd(a,b)$. Each turn of cost $m$ contributes $m-1$ zeros and a final one to the worker's own reply word. This exhausts the [recurrent phases](THEOREM.md). At 33 the periods of the replies from 96 and 0 are 141 and 8 with 1 present, 18 and 8 without. This gives one cycle of 1,128 turns or six of 72.

Index each possible future by the suffix **before** it. The replay checks every phase for agreement at these lengths and a collision one shorter, separately for each prediction.

| Input read locally | Forecast over the next 18 turns | Either preparation | Known extended |
|---|---|---:|---:|
| 38's previous gaps $m$ | $q$ | 49 | 46 |
| 38's previous gaps $m$ | $X=8$ | 49 | 46 |
| 33's previous bits $x$ | $X=8$ | 49 | 46 |

Given a positive forecast the last seven previous gaps suffice for 38 to predict the duration in receipts of the final turn. After the fact there are 23 words of 18 gaps at 38 and three words of 18 bits at 33 impossible on the reduced tree. At each observer these are exactly the positive cases. Every 17-symbol word also occurs on the reduced tree. These lengths refer to the specified streams and recurrent operation.

The replay tests actual earlier and later records around a cycle after 4,096 entrances, without wrapping the books. Both priorities give 10,152 windows on the extended cycle. Of 216 positive windows, 162 measure 117 receipts and 54 measure 120. Matching the nested payments finds all 216 receipts from 1 at 64 once each modulo the cycle. The direct twelve-worker run gives zero positives in 648 windows.

## Holding all twelve reports fixed

At selected entrances with 33 last paying 38, compare the two copies of each list, ordered by whether 1 last used collector door 0 or 1. Use the latest $A_i$ as marker. Multiple entrances can share a marker. This counts reports, with no claim of independent sampling.

| $q$ on copy 0 | $q$ on copy 1 | Matched lists |
|---:|---:|---:|
|120|120|23,868|
|123|123|7,956|
|120|117|1,404|
|123|120|468|

Exactly **one in 18** pairs gains the aligned reply. For example at zero-based entrances 4,815 and 155,418 the same last doors $(0,2,2,1,2,1,1,0,1,1,1,1)$ give 120 and 117 from payments 172 and 5,548 respectively, counting payments from one. In all 1,872 changed pairs the first 17 gaps agree. On the final turn alone the 38 count changes from 9 to 6 in 1,170 pairs and from 6 to 3 in 702. Each time 33 measures three receipt gaps.

## A constraint on any common dating

Suppose a reconstruction assigns dates in common units strictly respecting local and payment order. Write $C_j^-$ for the receipt immediately before $C_j$ at 38. It funds the call that leads to $U_j$, possibly via child replies, so
$$
 C_j^- < U_j < C_j .
$$
The replay checks the funding call by ordinal. Put $j=i+17$. On copy 0 the interval between $U_j,U_{j+1}$ strictly contains the interval from $C_j$ to $C^-_{j+1}$. On copy 1 it lies strictly inside the interval from $C^-_j$ to $C_{j+1}$. If the last turn changes from $d$ to $d-3$ receipts at 38, the two bracketing intervals have $d-1$ and $d-2$ gaps. Denote mean durations per receipt gap by $t_{33}$ on the three-gap intervals and $t_{38}$ on these brackets. Then
$$
 \frac{t_{33}^{(0)}}{t_{33}^{(1)}}\,
 \frac{t_{38}^{(1)}}{t_{38}^{(0)}} >
 \frac{d-1}{d-2}
 =
 \begin{cases}8/7&d=9,\\5/4&d=6.\end{cases}
$$
Separate constant clock gains cancel. A calibration keeping both local mean spacings fixed on these comparisons fails. The bound uses no flight time, work price or scheduler duration. Variable service and propagation are still possible. Extracting a gravitational lapse would require distinguishing those effects on the same records.

Run `python3 -IBS read.py` and `python3 -IBS pulses.py`.
