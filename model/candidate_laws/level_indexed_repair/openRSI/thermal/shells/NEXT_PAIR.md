# Can the least expensive clock at 23 answer twice more?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Ask observer 23 for the current and previous signed entries. A passive detector at either [six-reading minimum](TRIADS.md) fails when asked for two more pairs. This holds at **any** later dates for the two questions. If the first six answers are certain at the lower minimum, neither new answer can occur. At the higher minimum the two new success probabilities add to at most one.

These are tests on copies of the same uninterrupted preparation stopped at different points. We do not perform eight successive interventions on one copy. The [archive](warning.json.gz) contains one uninterrupted book per trial. Its entries supply the answers retrospectively. No physical stop, detector or elapsed time was recorded.

## What 23 records

Use [the same balanced purchases](INGRESS.md) at 21 and 38 from 40 units per donor up in multiples of 20. Keep both priorities separate. Read each row of this table as one ordered pair of signed postings, with positive for receipt and negative for issue. Number all postings from one after the purchase cut. Entry 33 is receipt 17. Entry 38 is receipt 20.

| Stop | Ordinary priority | Reversed priority |
|---:|---|---|
| 33 | −40, 38 | −40, 38 |
| 34 | 38, −10 | 38, −10 |
| 35 | −10, 38 | −10, 38 |
| 36 | 38, −38 | 38, −38 |
| 37 | −38, 10 | −38, 38 |
| 38 | 10, 38 | 38, 10 |
| 39 | 38, −40 | 10, −40 |
| 40 | −40, −10 | −40, −10 |

Every answer differs within a column. No new payment from 19 or 40 enters the additional causal past through posting 40 in either priority. The [boundary checks](INGRESS.md#what-breaks-the-exclusion) give the first failure of that exclusion.

## The prediction from the first six

Use [the three-observer timing comparison](TRIADS.md#a-quantum-reading-on-the-same-interval). Let $S$ be the sum of the widths of the total delays from 19 to 40, 19 to 23 and 23 to 40. Let $T$ be the duration at 23 from posting 33 to 38 inclusive of the endpoints, so $S\ge T$. Express durations in one station's units after fixed affine conversions. Let $E$ be the finite mean excitation of the entire autonomous instrument in conjugate units. Require a common time-independent generator bounded below, accounting for timing, power, controls and memory. At each stop use one fixed passive measurement with no outside date, stop index or command.

The exact six-answer minima require $S=T$. In the second row $\tau$ bounds every receipt gap at 23 from below. Both rows use a step $\Delta=T/(p-1)$.

| Condition | Minimum $ES/(\pi\hbar)$ | $p$ | First six dates in steps from 33 |
|---|---:|---:|---|
| Free dates | $25/6$ | 6 | 0, 1, 2, 3, 4, 5 |
| $S=3\tau$ | $36/7$ | 7 | 0, 1, 2, 3, 4, 6 |

Here is why **no choice of later dates works at equality**.

1. Every difference from one to $p-1$ occurs among the six samples. Different certain answers imply orthogonal supports. Cancelling common evolution gives zero spectral moments for these differences. At the minimum the [finite clock equality](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) fixes the excitation energies to $2\pi\hbar j/(p\Delta)$ for $j=0,\ldots,p-1$ with equal weights and no additional turns.
2. For a pure preparation the p successive unit steps form an orthonormal basis of its entire orbit span, invariant under evolution through **any** duration. The six certain answers occupy six orthogonal directions. The effects for either new answer must vanish on those directions.
3. For $p=6$ the effects therefore vanish everywhere on this orbit. For $p=7$ their compressions are nonnegative multiples of the projector onto the unused slot 5. The two coefficients sum to at most one because the effects belong to a single measurement. Whatever the two later dates, their separate success probabilities are bounded by those two coefficients.
4. For a mixed preparation decompose into pure eigenvectors of positive weight. Each component gives all six answers with certainty. Each must attain the same minimum because their mean cost attains the lower bound. Average the two probability bounds over those components.

In particular an instrument answering correctly at both extra stops must have **strictly greater** action than the six-stop minimum. A later known controller, a new external signal or a different measurement changes this test.

## What replaces the minimum?

If the next two posting gaps both equal $\Delta$ and the first six dates have the stated form, the differences now cover one through $p+1$. The same proof gives a sharp cost

```math
 \frac{ES}{\pi\hbar}\ge\frac{(p-1)(p+1)}{p+2}
 =\begin{cases}35/8 & p=6,\\16/3 & p=7.\end{cases}
```

Here use $S\ge T$ and keep the original span $T$ ending at posting 38. A Fourier clock of $p+2$ levels with uniform amplitudes and step $\Delta$ attains equality. Measure in its step basis, assigning the eight labels to their eight positions. The [date replay](next_pair.py) checks compatible assignments at $S=T$, for either priority and with the variation in any one of the three directions. For example, the [two-release test](TWO_FALLS.md) can use $K=16/3$ instead of $36/7$ if the seven-step clock's original sampling pattern and both additional unit gaps are independently established. At $r=2$ this raises the required lower bound on $\tau$ from $4G\pi\hbar h_1$ to $(112/27)G\pi\hbar h_1$.

**Without a bound on the wait there is no uniform improvement.** Keep the first six dates. Delay both extra samples by $kp$ steps, for a positive integer k. They now occur at $L=(k+1)p$ and $L+1$. Keep the p-level Fourier clock and add an independent equal superposition of two levels separated by $\pi\hbar/(L\Delta)$. Sum the two generators. The only coincident Fourier residues among the eight stops occur at separations of L steps, where the second factor has zero overlap. The eight translates are therefore orthogonal and admit the fixed measurement. The additional cost in units of $\pi\hbar$ is $(p-1)/(2L)$, tending to zero. This gives exact infima for eight readings, both unattained.

### Why the extra wait fits the same books

Add $kp\Delta$ times an integer at each dated event. Use $\lfloor(i+1)/3\rfloor$ at receipt i of 19 and one more at receipt i of 40. At 23 start at zero and increase by one at the following posting numbers, with $v=0$ for ordinary and 1 for reversed priority.

```math
 4-v,\quad22-v,\quad39,\quad58-v,\quad
 78+36j-v,\quad94+36j-v\quad(j=0,1,\ldots).
```

Use the last two sequences in increasing order. The additions never decrease along a causal comparison. Each delay into 40 increases by the same amount and every other delay is unchanged. All widths stay fixed. The addition is constant from 33 through 38, rises at 39 and stays there at 40. The [integer check](next_pair.py) verifies these properties for grants 40 through 120 in steps of 20. In the [recurrence](TRIADS.md#how-to-check-all-grants), every index retained across the two cuts increases its addition by four. The repeating part of the posting list shifts by 72 for four further jumps, and the receipt indices by 12. Thus the same insertion and translation proof applies to every larger balanced grant.

There is a timing consequence outside this window. With the width from 23 to 40 bounded, a sufficiently long wait at 39 requires a longer span at 23 from posting 19 to posting 22 (21 in reversed priority). Including observer 10 also forces a growing delay width from 23 to 10. A bound on that width gives an [explicit increase in the cost](FOURTH_WAIT.md).

## Could the first six answers forget the priority?

They agree for the first four stops. Require the **same** generator with a common ground reference and the same measurement for the two preparations. Use the same minimum row for both, allowing different step durations in a common unit. At exact attainment a single binary projective measurement on the complete instrument can distinguish the priorities at every date and leave either prepared orbit undisturbed.

To see this, take any pure component of each preparation. Both ordinary samples at 37 and 38 are orthogonal to all six reversed samples, by their distinct labels. For $p=6$ this already makes their projections onto the reversed orbit span zero. For $p=7$ the projections may only lie along reversed slot 5.

* With unequal step durations at least one reversed excitation energy is absent from the ordinary progression. Projection onto the reversed orbit commutes with the generator. A nonzero multiple of reversed slot 5 has weight at every reversed energy. It cannot be such a projection.
* With equal steps, two steps send ordinary slot 4 to 6. The very same evolution sends reversed slot 5 to slot 0 up to phase. Thus the projections of both ordinary samples can lie along slot 5 only if both vanish.

The orbit spans are invariant under forward and backward evolution, so all ordinary and reversed translates are mutually orthogonal across priorities. This holds component by component. Projecting onto the total ordinary orbit span gives the stated test on the promised preparations. The two spans require at least $2p$ dimensions and two orthogonal ground vectors. Two separate p-level blocks attain these costs for the six answers. A nondegenerate common ground therefore excludes simultaneous equality.

This last test concerns the ideal six-stop model. Access by 23 to the whole instrument is an extra premise. No local priority detector or persistent carrier follows from the dimension count. The recorded seventh and eighth answers already reject both exact six-stop minima for a detector required to continue.

Run `python3 -IBS next_pair.py` here. The replay checks the native answers, both sets of differences, the waiting construction and the extensions of the dates. The probability and dimension bounds use the spectral argument above.
