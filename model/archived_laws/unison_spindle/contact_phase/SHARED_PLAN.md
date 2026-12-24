# Can both hands advance on a common schedule of meetings?

[Later reports](study.json) in the two earlier samples admit
zero advance in the internal gaps under a common four-gap profile.
The [relay comparison](RELAY_PLAN.md) motivates varying those
gaps from home to home. Preliminary linear programs on L2-6093
and five relay preparations admit positive gaps of unequal
sizes. Those settings have yet to predict detector signs.

## 1 · New preparations

Before generating, book 96 further paired full Level 2 settlements
on Spindle and Loom, seeds 5010093 through 5105093 by 1,000,
on the [same standalone kernel](../paired_signals/standalone.py).
Require a replay of every arm, the same comparisons and transfers
and both active deliveries to homes 0 and 319. Count each sign
once per law. Retain all starts. Preserve every missing reading.

## 2a · Freeze a clock hypothesis from the two agendas

Identify a meeting by the pair of homes. Assume one instantaneous
shared event and free advance between events, in one unit.
Per preparation minimize the largest gap between successive
meetings at any home with every such gap at least one.
Check the optimum by an integer assignment and a closed walk.
Among minimizing assignments use the earliest solution
with all times nonnegative, scaled to span the unit interval.
The order alone supplies this comparison rule. Use no scheduler
times, hand answers or measured meter gains to construct it.
Also find these extrema on the two earlier later-report panels.

Use the same placement every report. Let the earliest and
latest meeting have coordinates x and x+y within the period.
Test the full triangle x, y ≥ 0, x+y ≤ 1. Multiply by the
prescribed opening angles for each arm. Give all homes the
same beginning and end for this trial. At transfer the hand
continues from the common event at the other home. Include
the nominal placement (1,0) and the widest spacing (0,1).
A different allocation can change the forecast even at the
same total phase. Test explicitly for ties.

Use reports one through 48 or settlement. Use a freshly
prepared or just reset hand passing through zero or one
exchange, including reverse paths. Use the same signed
measurements and link reconstruction as in the
[later comparison](later.py). Compare all predictions by
squared loss with the fixed native reference forecast,
risk 0.001 per arm under the conditional sign law. Cover
the entire placement triangle. Check the calculation by
following hands directly through both stations' records.
These readings will serve as a separate test of a specified
clock assignment. Fitting the unknown placement to these
signs gives an interval, not a held forecast for that fit.

## 2b · What could the relay measure?

On the earlier relay cases subtract the wait, using only
placements and spacings covered by the new comparison.
If even this calibrated interpretation leaves the elapsed
return unresolved, give two compatible alternatives.
Distinguish a restriction on one schedule from evidence
of an independent clock or range. Scope the result to
these delivered comparisons and this choice of units.
