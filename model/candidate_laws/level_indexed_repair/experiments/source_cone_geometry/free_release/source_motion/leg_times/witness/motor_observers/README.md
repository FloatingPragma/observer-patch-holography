# What the motor payers can tell X about Y’s wait

X launched its original freely moving unit after its third motor receipt. Y received that unit, heard one tick and forwarded it to Z. How long did Y wait? On the same formed …788043 mount, we now also read the journals of the three independently funded motor **payers**. We repeated all four ordinary radar programmes after the caller's second or fourth mark. All eight held echoes returned with B and C silent and both source bids unchanged. The one-grant trials on those two marks also reached their second payee. The original third-mark trials and idle control replay exactly on both collars.

## How long can both legs together take?

Call the time from X issuing the free payment to Z receiving its second transfer **S**, in X's own motor periods. For the held programmes the recorded order, with repeatable phases on matching station histories and numbered marks on restored copies, puts the launch after X₃ and the Z reception before X₆. This gives **S < 3 X turns**. It requires neither distances nor equal rates. On the repeatable-period calibration the corresponding Y wait, from receiving to issuing, is **less than one X turn**.

There is a shorter bound that uses only two outward signals. In the two Y-funded radar programmes Y issues to Z at the exact local prefix `0c0c0c09`, then issues to X at `0c0c0c090a`, following the common formation `0d08`. The Z landing matches the original free landing's complete local prefix. X hears the second pulse before X₄. Consequently:

**S < 1 X turn + d(Y → Z) − d(Y → X).**

Here each duration is the elapsed time of the named outward pulse in the same reconstructed clock graduation. If the first outward transit is no longer than the second, **S < 1 X turn**. This inference uses no radar return time. The reader also verifies **S < 2** if both edges have repeatable reciprocal times with no assumption on their relative speeds, and **S < 1.998** when one speed is assumed only for the two free-matched outward legs X→Y and Y→Z, leaving Y→X unconstrained.

## What the new launches calibrate

For every j from 2 through 6 the records give Xⱼ < Yⱼ < Xⱼ₊₁. Four consecutive Y periods therefore span strictly between three and five X periods. The following bounds allow separate Y and Z origins. Each endpoint of each order-only *period* interval can be approached and is excluded by a strict measured order. Without the held launches the old Y range extended from 1/2 to 3/2, and the old order alone gave no finite upper Z period.

| Clock in X turns | Local and bilateral order on repeated trials | Also assume reciprocal echoes and one speed on the common work ruler |
|---|---:|---:|
| Y period | (3/4, 5/4) | (3/4, 5/4), necessary |
| Z period | (4/13, 5/2) | (0.7002, 1.5), necessary |

No subdivision of the motor payers' turns is assumed in these bounds. Every bracket and the source test refers to an observer's records. The causal order between distinct trials is inferred only where the repeatable-clock premises identify local phases.

## Does the original flight speed up inward?

On the [budget-matched ruler](../../../live_ruler/motors/radar_prices/equal_budget/common/README.md), the answer changes when Y’s wait equals 0.761239 times the first transit, under the one-speed identification for the two free-matched tickets. At the previous example graduation the first transit is 1/8 of X’s motor turn, and the dividing wait is 0.095155 turns. The checked accounts give waits of 0.031576 and 0.125326 turns, so the mean radial-speed change can still have either sign. If each of the three outgoing motor door phases repeats, the exact allowed wait interval at that graduation is **(1/64, 23/32)**. Even under an extra calibration dividing every motor turn into three equally spaced issue phases, the interval is **(1/64, 131/192)**. The latter upper bound uses an actual Y-motor issue preceding its next paid door. Both waits survive even with equally spaced motor-door phases.

These two wait intervals use equal periods, the previous Y and Z origins 11/64 and −59/64, X issuing at 97/32, and the common optical-duration ratio √(191/192). The door phases otherwise have independent unknown origins. The small improvement to the upper wait bound comes from the supplied thirds calibration on the full payer journals and is already present on the original third-mark programmes. The held timing change independently restricts relative periods without this extra assumption.

[Prospective test](PLAN.md) · [Full new signed journals](books.json.gz) · [Exact certificate](certificate.json). Run `python3 -ISB read.py` to verify strict bounds, attainable limits and the complete alternative dates. Run `python -IB acquire.py` for the native replay or `python -IB solve.py` with SciPy to independently search for the bound certificates.
