# The same four-turn cost with one return rhythm doubled

**2a and 2b · Bounded Level 202, seed 1486.** Once the relay purchases have ended, a single extra unit in the earlier preparation changes observer 40's repeating return word from **1001 to 1010**. Observer 8's later squared current keeps period four. Together the earlier currents predict 40's individual returns. Both sponsors spend ten net units per four turns in either preparation. The sponsors continue paying throughout. This tests a driven clock after the workers stop buying.

[Recount](release_transfer.py) · [First two instruments](TWO_READINGS.md) · [Current definition](CONTINUING.md) · [Single-purchase control](SIX.md)

## A change that one sponsor can read

Use the direct opening with one unit bought at each worker. In both copies give 8 another unit at receipt 114. In just one copy also give 23 a unit at receipt 118. Add $6s$ at both relays for the [shifted trials](PAIRED_PROBE.md). Both priorities and shifts 0, 1, 5, 12 and 18 give ten matched pairs. Even the complete signed words of 19, 8 and 21 agree between copies. The word of 38 gains two final entries. The reports in the books are a separate channel.

A turn is a sponsor's triple of issues. Write $R_k=1$ if 40 receives a payment between its turns $k$ and $k+1$, zero otherwise. Read the signed [ring current](CONTINUING.md#two-readings-from-the-same-payments) at 8 and 23 on sponsor increments **174 to 197**, using absolute sponsor counts from 19 and 40 respectively. Each current is the oriented total newly entering a relay's signed past. The observers can compute it by pooling their books. All worker purchases precede both initial cuts.

| Earlier extra purchases | $J_8$ | $J_{23}$ | $R$ |
|---|---|---|---|
| 8 only | $0,-2,2,0$ | $0,1,-1,0$ | 1001 |
| 8 and 23 | $0,-2,2,0$ | $0,-1,0,1$ | 1010 |

Each row repeats six times. **$R_k=1-J_{23}(k)^2$** in both. Each signed current still has period four. Squaring removes every second distinguishable phase at 23 only on the paired row.

## A forecast from the earlier records of 8

After the initial six units let $m$ and $n$ count the extra purchases at 8 and 23. Keep the paired [gap preparation](PAIRED_PROBE.md), with gap $g$ measured by 10 on receipt $54+3s$. In the earlier six-unit controls keep the same direct opening and equal split. The tested $(m,n)$ are $(0,0),(1,1),(3,3),(1,0)$. The rule was found on archived runs. The last twelve readings are withheld in the calculation only.

On gap one, use 8's increments $k-9$ and $k-8$ for $k=186,\ldots,197$.

$$
2J_{23}(k)=
\begin{cases}
J_8(k-9)+J_8(k-8), & m=n,\\
-J_8(k-8), & (m,n)=(1,0).
\end{cases}
$$

This predicts the individual return at 40 as well. The later input cut at 8 already lies in the past of the cut at 23 on sponsor receipt $k-3$. From there a payment reaches 40 before it begins turn $k$. The comparison uses that contact order. It does not assume the full contents of the observers' notebooks travelled in the payment.

All **9,672** predictions agree on 806 gap-one settings. In the other 672 settings gap three makes $J_8$ identically zero here while 40 still sees alternating returns. Applying the first equation on those controls misses six of twelve returns every time. Thus the timing relation needs the preparation.

The panels include [two readings](two_readings.json.gz), [three probes](three_probes.json.gz), [further spacings](three_clocks.json.gz), [uneven schedules](uneven.json.gz), [work controls](quiet_work.json.gz), [one pair](paired_probe.json.gz) and the direct hold rows from [the six-unit panel](six.json.gz), [its threshold sweep](last_issue.json.gz) and [additional shifts](follow_up.json.gz). The one-pair archive gives the same rule on 160 settings after inspecting the other paired panels. A setting can reuse a history.

## Reflection and a nonlinear phase comparison

On gap one with $m=n$, centre the squares as $x=J_8^2/2-1$ and $y=2J_{23}^2-1$. Both are signs. Give equal weight to the four origins of a repeated word. This defines the stationary comparison on that word. The [optical chart](PREDICTION.md) dates the two sponsor arrivals half a turn apart, 23 later. Index the second sign by $k+1/2$.

On each run the lag correlations of $x$ and $y$ are $\cos(\pi j/2)$ and $(-1)^j$. Every cross correlation of the two signs is zero. Yet

$$
x_k\, y_{k+1/2}\, x_{k+1}=1.
$$

Thus the first sign and the middle reading predict the next sign. A rotation through the four pairs $(x,y)\mapsto(xy,-y)$ fits this response. Two independent waves with the observed individual correlations would miss the three-way product. These are harmonics in recorded counts. The rotation does not identify a free particle.

Reflect about an $x$ reading. Sending paired indices $k$ to $-k$ at 8 and $-k-1$ at 23 preserves the whole word distribution. Sending both to $-k$ changes it. This checks the half-turn assignment on the paired squared readings. The period also allows other offsets.

**Reflection positivity fails even on the staggered dates.** Reflection through the middle reading would require both
$E[x_k\,1[y_{k+1/2}=\pm1]\,x_{k+1}]\ge0$. Equivalently the absolute three-way moment must be at most $E[x_k x_{k+1}]$. The observed comparison is **one against zero**. On the negative middle selection the expectation is $-1/2$. A stationary reversible diffusion with instantaneous readings at those dates cannot give the exact table. These currents are constructed from intervals. Neither a general field representation nor a noisy detector with memory is excluded. A positive Euclidean transfer from these samples gives no energy.

## The work comparison

After each complete triple count 600 plus receipts minus issues. Between any two endpoints four turns apart from 174 through 198, each sponsor makes twelve issues and receives two payments. The net cost is ten. With both relays topped up together the cost per two turns at 40 is five. On the single-purchase control a complete period takes four turns and costs ten. A calibration proportional to **cost per period** therefore predicts half the old rate when the return rate doubles. This ledger does not independently measure rest energy. The equal spacing of sponsor turns is a calibration assumption.

Run `python3 -IBS release_transfer.py` here. It verifies the record digests, signed counts, causal inclusions, return words, cyclic comparison and ledger costs.
