# Can two outside groups see which way the signal starts?

**Janus Scatter · 2a · Observer measurements.** Yes, for the four common preparations below. All addressed signs outside eight contacts are identical across the four cases. Nevertheless two disjoint groups distinguish them from directions in fresh replies. The final law remains open.

[Plan](PHASE_PLAN.md) · [Reader](phase.py) · [Scores by entry and book digests](phase.json) · [Checks](test_phase.py)

## 1 · What is hidden

On 80 homes use the positive comparison hand and the twelve [planned circuits](PHASE_PLAN.md). They occupy 70 distinct homes. At each end of eight contacts between circuits the two exterior signs have the [reflecting orientation](BLIND.md). Vary the two opening signs along each such contact. The two exterior outputs remain fixed and the interior signs swap on every active entry.

Start all eight contacts the same way. Label the cases by the direction of the added negative signs. **Neither** and **both** give stationary patterns. **Right** starts with a negative sign going from left to right and **left** starts in the reverse direction. Both alternate. All addressed signs followed the forecast on every receipt of all 8,192 settlements. This check uses the complete books.

## 2a · What reaches the outside

The left group has 14 distinct exterior neighbours and the right group 13. Neither includes any of the 16 endpoints. A home can serve several contacts within its group. At entry $r$ the endpoint responds on its interior contact to one of the directions $p,q$ sent by its exterior neighbours at $r-1$. Both neighbours receive a copy of the word including this fresh first reply $a$ at $r+1$. The reader checks the copies and uses route tags to locate the pages. Only $p,q,a$ enter the score.

The two exterior signs have opposite values. The [route calculation](SIGNAL.md) gives mean route $m=M+(32/729)s$, where $s$ is the sign entering from the interior **one entry earlier**. The forecast uses the preparation, side and parity to give $s$. The two values of $m$ are about 0.09047 and 0.00267. The conditional probability of $a$ is
$$
\frac{2+a\cdot(p+q)+m\,a\cdot(p-q)}{24}.
$$
The [plan](PHASE_PLAN.md) gives the conditioning and error bound. Remove the common term with $m=0$ from each log score. Sum at entries 2, 5, 8 and 11 over eight contacts and 2,048 bookings, for 65,536 comparisons per row.

| Preparation | Group | Neither | Right | Left | Both |
| --- | --- | ---: | ---: | ---: | ---: |
| Neither | Left | 59.71 | 31.85 | 31.05 | 3.19 |
| Neither | Right | 58.25 | 28.68 | 32.69 | 3.13 |
| Right | Left | 13.56 | 26.13 | −10.75 | 1.82 |
| Right | Right | 9.47 | 29.09 | −17.93 | 1.68 |
| Left | Left | 20.16 | −9.99 | 32.17 | 2.02 |
| Left | Right | 9.88 | −19.28 | 30.86 | 1.70 |
| Both | Left | −37.21 | −17.82 | −19.07 | 0.32 |
| Both | Right | −41.75 | −22.08 | −19.49 | 0.18 |

The smallest lead was 12.01 over a threshold of $\ln480\approx6.17$. All 24 comparisons passed. Under independent ideal draws the chance of any rival beating the generating forecast by that threshold is at most 5 percent. Sides share releases and the arms use matched bookings. The target is one common pattern across eight contacts. The data do not establish identification of eight arbitrary phases in a single release.

## 2b · What the groups agree on

The groups identify the same preparation using a shared chart and local receipt order. Period two leaves any whole number of missed cycles undetermined. A coin with the same conditional bias could reproduce this detector's verdict probabilities. The experiment establishes neither the mechanism uniquely nor elapsed proper time, propagation of a free particle or a rest energy.

## Replay

Set `KERNEL` as in the [replay guide](README.md#replay). From the repository root run

~~~sh
python -m model.candidate_laws.janus_scatter.phase "$KERNEL"
~~~

The [archive](phase.json) uses the column order above for both cases and forecasts. For each case the groups appear left then right, with entries in increasing order. The digest covers complete Collider books in booking order, each checked against Python settlement. Compare digests exactly and scores to rounding precision.
