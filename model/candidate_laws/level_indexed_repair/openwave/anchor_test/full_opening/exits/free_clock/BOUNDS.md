# How uneven must at least one receipt clock be?

**2a and 2b · OW-03.** On [opening 1744](../TWO.md) the free probe from 26 makes 119 working transfers before collection. Even with an arbitrary positive time for every step, some worker's longest receipt gap exceeds **5.7858 times** its shortest. This sharpens the [three-clock bound](../range/README.md) by including every worker. The [appointment experiment](../switch/README.md) gives an additional test if a clock calibration is to transfer between flights.

[Signed probe](../two.json.gz) · [Signals](../switch/echo.json.gz) · [Reader](bounds.py) · [Integer certificates](intervals.json)

## What is timed?

Take two consecutive receipts at one worker during one free flight. Follow the intervening payments to their receivers and add the elapsed intervals along this chain. Each recipient is the next payer. The order comes from the signed books. No interval is assigned to a service visit, the first launch or the terminal payment.

Assume one increasing elapsed coordinate for comparisons along each flight. Each worker may use its own origin and fixed unit. Let $D$ be the largest, over workers, of that worker's longest gap divided by its shortest. The question is how small $D$ can be. The ratios are unchanged by a separate change of unit at each worker. Arbitrary local changes of rate could instead make every receipt clock uniform in its own time. Such descriptions need a translation to the elapsed coordinate for this comparison.

| Data and assumptions | Gaps | Bounds on the infimum of $D$ |
| --- | ---: | ---: |
| Free probe alone, order only | 81 | 5.7858–5.7859 |
| Include two signals, fixed delay for each ordered triple of stations | 87 | 5.7858–5.7859 |
| Same three flights, split handling and flight time | 87 | 6.8009–6.8011 |

Both ends of each interval are strict. For the last two rows use one time unit across flights, with unrelated origins. Pool each worker's within-flight gaps before taking its ratio. The extra flights are the single payments released at 26 or 30 **after** the paid warm-up in the first round on separate copies. Use ordinary priority, 34 then 37 and settings 1,1,5. The later free probe on each copy has the original signed pages. No gap bridges different flights or includes the intervening paid comparisons.

In the second row a receipt at $b$ from $a$ followed by a receipt at $c$ from $b$ takes a fixed positive $d(a,b,c)$. The third row requires $d(a,b,c)=h(a,b)+f(b,c)$ with both terms positive. The [shorter first return](README.md) gives another way to test this distinction. Neither model is forced by causal order.

**Where the stricter bound comes from.** Only four comparisons in its lower certificate need a second flight. Number working receipts along each chain starting at one. Compare 17's gap from 5 to 25 on the free probe separately to its gaps 1–3 and 3–9 on the signal from 26. Compare 18's gap 84–102 separately to 4–6 and 6–8 on that signal. The signal from 30 is included in the upper construction. Under the pooled comparison a cap of six therefore distinguishes the two delay models. Measuring such a cap requires independent timing.

## Integer proof

Run `python3 -IBS bounds.py` here. The reader replays the selected flights. It uses positive unknown lengths $x_j$, one per successive transfer interval, triple or handling and flight term as appropriate. Every gap is a sum $A x$ with nonnegative integer coefficients. Compare every ordered pair $A,B$ of gaps of the same worker.

For a proposed lower endpoint $l/10000$, a cap there would require $(10000 A-l B)x\le0$ on every pair. Multiply those inequalities by the listed integer weights and add. **Every coefficient of the sum is strictly positive.** The same is true for some slightly larger cap by continuity. This proves the strict lower bound even on the infimum. For the upper endpoint the certificate gives explicit positive integer lengths satisfying every inequality strictly. The keys name worker, flight and receipt positions. The lengths follow first appearance in the reader's gap construction. A term outside all gaps, such as the turn 17 → 26 → 37 on signal 26, may be assigned any positive duration in the triple model.

The certificates were found retrospectively by linear programming, then scaled, rounded and checked by integer arithmetic. To search again, require each coefficient in the weighted sum to be at least one with nonnegative weights. For the upper construction require lengths at least one and slack at least one. The search needs no physical time unit. The bounds concern calibrations of the stated readings. They do not infer a proper time, an oscillation frequency or a rest energy.
