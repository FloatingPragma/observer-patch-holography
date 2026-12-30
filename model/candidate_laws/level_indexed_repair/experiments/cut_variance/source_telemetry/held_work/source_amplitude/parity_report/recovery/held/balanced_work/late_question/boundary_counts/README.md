# Which payments cross the late-question interval?

**A counter that never sees the answer key can distinguish following the cue from using the two facts.** Use the last of the [five registered causal intervals](../HOLD.md). It starts when 30 receives the ticket from 15 on door 2, ordinal 635, and ends on 51's receipt 1747. Include both endpoints. Count a ticket as entering when its issue is outside this interval and its matched receipt is inside. Keep issues and receipts as separate, ordered events. The counter uses only the signed journals and the fixed endpoints.

| Response | One incoming crossing | Two | Three |
|---|---:|---:|---:|
| Initial, cue | 12 | 0 | 12 |
| Initial, reversed cue | 0 | 24 | 0 |
| Initial, correct response | 6 | 12 | 6 |
| Initial, reversed correct response | 6 | 12 | 6 |
| Held, cue | 12 | 0 | 12 |
| Held, one-bit memory | 3 | 18 | 3 |
| Held, full circuit | 6 | 12 | 6 |
| Held, ordinary service after the question | 12 | 12 | 0 |

Every row contains 24 trials. Retrospectively decoding the question's inversion bit P and the early-payment indicator W gives **incoming crossings = 1 + P + W**, **outgoing crossings = 2 + W**. The crossing count was computed before this decoding. Exactly two incoming crossings mean the payment disagreed with the cue. At independent reversal probability e this indicator has probability e on the cue programme and 1/2 on the complete programme. At e = 1/4 its binary entropy has derivative +ln 3 on the cue programme and zero on the complete programme. The mean incoming count stays two on both programmes as e varies. For the free control, all local predecessors and paired payment ends needed from the much longer free continuation after the question fit in ten events.

**Why this cannot select the proper area.** Each of the five registered intervals, across all 168 mounted and 24 free trials, contains events at just 30 and 51. Every interval has a unique causal ordering: its largest set of mutually incomparable events has size one. The incoming count measures communication across the selected event boundary. It contains no transverse length or area measurement. The change in the indicator's entropy measures the cue's relation to the payment.

Even if these ordered events admit a smooth spacetime description, their order cannot fix a transverse proper area at fixed volume. A positive conformal rescaling preserves causal order. On a spacelike region a small smooth scale variation f gives volume variation proportional to the volume integral of 3f and boundary-area variation proportional to the boundary integral of 2f. A variation supported on an unsampled boundary patch and a compensating interior variation can cancel the first integral while changing the second. They can both avoid the finite observed clock trajectories. This illustrates the missing geometric premise; the two reconstructions need not satisfy an independently imposed gravitational field equation. A measured transverse scale on the same boundary, an independent fixed-proper-volume comparison and the calibrated entropy-area balance would give the entropy team's three predictions a physical test.

Run `python3 -ISB read.py`. The reader uses the four existing source and decision archives as published at `805815a183`. Opening 1502 identifies one bounded Level 202 preparation.
