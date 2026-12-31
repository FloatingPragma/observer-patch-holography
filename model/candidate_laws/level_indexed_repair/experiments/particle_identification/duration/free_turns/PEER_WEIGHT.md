# One moving purchase, two time comparisons and a work reading

**The purchase that saves one grant also carries a measurable change in return time.** On four routes observer 12 and the listeners at 52 recover changes of 0, g, 2g and 3g from the shortest of those routes. Here [g is a positive change](PEER_STEPS.md) calibrated on separate releases. The readings include handling. The two comparisons on each flight share a path.

This is level-indexed repair v0.1, bounded Level 202, q97, seed 1477. We use the settled account, paid changes of first exits and one fresh grant at 27. No controller intervenes on the measured flight. The calibration uses a controller and assumes repeatable delays for matching local histories since release. The final law remains open.

## 1 · What travels?

The [advance predictions](PEER_WEIGHT_PLAN.md) include an unchanged reference flight. On each release match every payment to its receipt in order on that contact. Follow the single excess from 27 to 207. Test the work available on separate copies at both marks at 12, the first two receipts at 52 where present and the stop at 207. The original route misses 52.

| Copies tested | Three issues with the surplus | With one unit withdrawn | After replacement |
|---|---:|---:|---:|
| 12 moving cuts at 12 | 2 fresh grants | 3 | 2 |
| 10 moving cuts at 52 | 2 | 3 | 2 |
| 6 stops at 207 | 3 | 4 | 3 |

At each cut, withdrawing one unit before continuing the flight removed every later payment. Buying a replacement restored every issue and receipt. There were no later payments at the stop in either case. The three jobs use copies separate from the continuing flights. The records track a transferable surplus. Even an exact subsequent record cannot tell whether the original or a replacement funded it.

## 2a · What 12 and 52 can read

Every time, 12 hears 27, pays 5, hears 5 and pays 25. Mark the two receipts. On the five routed purchases, 52 hears 33, pays 79 and hears 79. Mark those receipts too. Neither local sequence distinguishes the settings. Ask 79 and, where needed, 110 which payers they heard before replying, as in the [separate clock experiment](PEER_SEPARATE.md).

| Route | Transfers between marks at 12 | Change at 12 and 52 from setting 7 |
|---|---:|---|
| Original | 10 | No comparison at 52 |
| 7 | 22 | Reference |
| 8 | 24 | g |
| 9 | 26 | 2g |
| 10 | 28 | 3g |
| Through 108 | 26 | Open on the original calibration, 2g with the extra comparison below |

Follow payments from one receipt to the next. Subtract the path at setting 7. The terms outside the two marks at 52 cancel exactly, including their local histories. The 64 earlier calibration releases imply the displayed multiples for settings 7 to 10. Thus even without an absolute calibration the longest interval at 12 exceeds 3g. A count of transfers supplies no time unit.

## 2b · How a meeting settles the comparison through 108

Through 108 the first reply at 79 goes to a new address. The original timing equations omit that passage. One can delay it and all subsequent receipts on that single flight by a small amount while preserving every local order and earlier equation. The inner and outer durations both change. Their agreement alone cannot settle the comparison with setting 9.

We then [predicted a separate test](PEER_BRIDGE_PLAN.md). Use the old 9/9 race through 67 and a new one with the alternative loop. In each race start at the first receipt at 16 from 7. Follow the issues to 33 and to 7 separately. At entries 12 to 14 observer 16 hears 29, hears 33 and pays 7. Both paths end at the third receipt at 7 from 16. Their signed sums of delays must agree.

The path starting toward 33 is identical in the two races, term for term. Subtract the two paths starting toward 7. The ten remaining terms are exactly the difference between the two 26-transfer readings on the single purchases. That difference must therefore vanish. Either trigger gives the same proof. The two purchases being timed contribute no calibration equations.

## Why these records cannot fix a single interval in units of g

There is a general obstruction for this delay rule. Give each receipt a description consisting of its payer, its home and the ordered local entries before it since release. Each passage label includes both endpoint descriptions. In any finite family with strictly ordered dates, shift each receipt of one chosen description by the same sufficiently small amount. Hold other receipts and issues fixed. Every strict comparison survives. The new delay of a passage changes by the shift at its end less the shift at its start. Delays still repeat on matching labels, and these changes sum to zero around every circuit.

Consequently, a linear comparison can be fixed only if the net coefficient at **every receipt description** vanishes. This condition alone is insufficient, as the original comparison through 108 shows. A single interval between distinct receipts at one home always fails the condition because the later receipt has a longer prefix. In contrast, g has zero net coefficient at every description. Further finite races of the same kind cannot fix a single such interval in units of g. This argument assumes only strict order and the stated delay equalities. An independently established restriction on detector delays could change the conclusion.

For a concrete check, add one to all dates of receipts at 12 from 5 in the [strict example](PEER_CLOCK.md#2b--what-earns-a-number). Every interval at 12 in the table increases by one. All differences and g stay fixed. These records establish neither proper time nor inertia, charge, spin or electron identity.

## Replay

Run `python -IBS peer_weight_read.py` to check the [six flights](peer_weight.json.gz), the [two comparisons](peer_bridge.json.gz) and the earlier calibration. With the native dependencies run `python -IB peer_weight.py` and `python -IB peer_span.py bridge`. Both reproduce the archived records in both service orders.
