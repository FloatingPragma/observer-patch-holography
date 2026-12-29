# An electric comparison for every stock and door on these openings · OW-01

Ada calibrates a full exposure by advancing an electron standard through exactly one unwrapped phase turn. Give one eighth of that exposure to a separately held product, comparing with an idle path. An exact half charge would return one sixteenth of a turn. No portable grounded phase meter on the measured forty contacts can give that reading. The closest possibilities are 7/120 and 8/120. The gap is **1/240 of a turn**.

This conditional prediction covers **every** combination of the indicated readings, including combinations never prepared in the runs. It removes the need to select a particular binary or ternary calibration. It still needs a physical identification of the phase on the same preparations.

## What the measured contacts force

At the chosen exposure let a stock increment at register $u$ contribute $h_u$ turns modulo one, with no assumed denominator. Allow a local ready-door offset. Conservation under a payment to $v$ requires that offset to advance by $h_u-h_v$. The [forty measured full turns](../../../README.md) give $3h_u=\sum_{v\sim u}h_v$ modulo one when the same stock values apply to those trials. The [free releases](README.md) test the changed doors on their own later prices.

| Coverage of the instrument | Smallest common period $N$ | Exposure excluding both signs of one half | Exposure forcing all charges whole |
|---|---:|---:|---:|
| One portable calibration on all three placements, zero at all six collector registers | 120 | 1/8 | 1/120 |
| The forty working triples with portable gains, no grounding, products compared at equal total stock | 240 | 1/16 | 1/240 |
| One fixed placement, zero collector gain, all local service equations on its 38 working sites | 6,480 | 1/16 | 1/6,480 |

Here $N$ times any covered contrast is zero modulo one. With no grounding, adding the same amount everywhere is free, so the second row covers only sums with zero total coefficient. On one placement use its measured roster and assume the payment equations also hold for its collector exits. The last row needs no calibration transfer between placements.

**Proof of the periods.** Form the matrix with 3 on the diagonal and −1 at each working neighbour. Remove the two collector rows and columns for a fixed placement. Multiplying the exact inverse by 6,480 gives an integer matrix. Multiplication back yields 6,480 times the identity. A column of the inverse read modulo one satisfies all equations and has an entry of reduced denominator 6,480, proving sharpness. For the portable comparison without grounding first subtract the value at 38 and omit its row and column. The same calculation gives 240. The omitted equation follows because the rows sum to zero on the reciprocal graph.

For the six grounded registers the [checker](periods.py) combines the inverse rows for 30, 31, 32, 33 and 39 with each target row. It verifies an **integer** combination of working relations giving 120 times the target, up to the six zero registers. This works for every register. The independent [order-120 witness at 8 and 5](read.py) proves sharpness. Every door difference is a sum of stock differences by the individual payment equation.

## What would decide an electrical reading

Let $q$ be a sharp charge in the electron unit. Assume the calibrated relative phase at exposure $1/k$ is $q/k$ turns modulo one and that **at that setting** it is a covered meter. Then $Nq/k$ is an integer. Choosing $k=N$ gives whole charge. For $N=2^s m$ with $m$ odd, $k=2^s$ gives $mq$ integral, excluding every odd half. The primitive examples allow a half-turn after every smaller positive repeat count. These are exact implications. At finite precision the half-charge prediction is $1/(2N)$ turn from the nearest allowed phase under that test. Include exposure, transfer and detector errors. Arbitrarily small fractional deviations require additional information or exact closure.

A key control on [the relocated difference](README.md) is to vary the exposure. A nonzero continuously varying response cannot factor through this same finite account at **all** exposures. Its allowed phases would be a finite set and a continuous function into that set is constant. A real charged response therefore needs further information away from the test setting. Establish the meter at the test setting independently of the charge prediction. The present notebooks establish the turns, priced doors and contact relations. Observers have yet to establish an electromagnetic phase on the full set of independently isolatable products. No numerical period here is asserted for Level 202.

Run `python3 -IBS periods.py` for the exact matrix and threshold checks.
