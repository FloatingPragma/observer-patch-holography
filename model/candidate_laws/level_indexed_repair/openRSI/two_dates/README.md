# Two possible dates and one decision at the counter

**[PC-002182](https://openrsi.foundation/openrsi-physics/commons/p/PC-002182/) · 2a and 2b · 1 January 2027.** Which information must a clock report? Two equal-probability delays give an exact energy–time error product constant of **0.295053062475** to the digits shown when only the date distribution matters. Keeping the delay label raises it to **0.5**. These are dimensionless coefficients multiplying ℏ. They concern the errors of one joint quantum measurement.

* [Proof of the region and sharp constants](REGION.md) for a canonical positive-energy clock with finite delay noise. This includes a free particle with Kijowski arrival time followed by a random delay. It answers a class of the Commons problem. Earlier work already covers the canonical clock and gives a variational formula for general stationary noise.
* [Apparatus](POINTER.md) and [finite recoil](RECOIL.md). A full-line auxiliary pointer attains the constant. For the specified apparatus with nonnegative recoil, we give the leading excess cost at large mean recoil. Its inverse fifth power comes from the two distinct delays.
* [Measurements on the repair law](records.py). Which work measurement at P recovers an elapsed count lost by a reader of the endpoint records? On two pairs a buyer can tell with one bit. The smallest fixed purchases that work over the full panel are different.

## What H and P can agree on

Use the [two drives](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/calibration/README.md) on bounded Level 202. P, H and D start at 321. S, X, F and Y start at one each. H counts P receipts and P counts H receipts. At P's 48th intake issue one to three additional payments from P. Keep both placements and the original short commands. The extra copies use a second grant to Y at 32. At H counts 41 and 65 identify the corresponding P groups by the issue and receipt on that directed contact. Keep the next seven intake sizes at P starting with each identified group, and X's later report numbers and dates at H. Hide the grant, command and intervening part of P's book.

The [earlier experiment](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/calibration/PLAN.md) distinguishes these two E30 preparations by a Y receipt at F. Here we keep F silent to the reader. Compare one extra issue with the second grant against three extra issues without it. P can buy 360 issues on a separate copy, other payers closed, taking a fresh unit only when needed. Each shorter order is the corresponding prefix of this same transaction. The comparison is retrospective.

| P | H | P windows, identical in each pair | X numbers and H dates, identical | P counts | Issues affordable after the command |
|---|---|---|---|---|---|
| 662994 | 662999 | 1232222 and 2222321 | 32 at 86 and 35 at 94 | 24 or 23 | 278 or 276 |
| 1728332 | 1728345 | 3123222 and 3222232 | 32 at 85 and 35 at 93 | 24 or 23 | 277 or 275 |

H counts 24 in either case. One of H's receipts in the three-issue run came from the command. Across these two pairs **277 is the only common purchase length** for which the yes or no need for a fresh grant separates the gaps on both placements. The distinguishing lengths are 277–278 and 276–277. A positive shortfall identifies 23. A purchase at 276 misses the first pair, and at 278 both alternatives need funding on the second.

## What survives over all 24 releases?

Keep only the placement and the two purchase records. Use the six second-grant and eighteen original command releases, measuring on disposable copies immediately before and after the command. Let $c$ be the number of issues the buyer can fund before the command and $m$ its number of extra issues. The two records are strings of zeros followed by ones. For orders of lengths $u,v$ their counts of ones are

$$
 B_0=(u-c)_+,\qquad B_1=(v-c+m)_+.
$$

Before the command the largest $c$ is 280. Afterwards the largest $c-m$ is 279. With **280 before and 279 after**, $m=1+B_1-B_0$ in every case. At P 662994 the command reaches H if $m\ge2$. At P 1728332 it reaches H if $m=3$. Subtract that bit from 24. All 24 counts agree on opening P's intervening book.

Both lengths are necessary for these fixed, separate purchases. At P 662994 the second-grant E301 and original G432 give the same remaining 278 but began at 279 and 280, with opposite clock answers. Even an arbitrarily long later purchase cannot repair an earlier one of at most 279. On the original G431 and G432 the earlier capacities are both 280, while both later purchases cost zero up to length 278. Placement also matters. Under E302 at the first placement and G432 at the second the capacities are 279 then 277, yet only the first command includes H. These ties survive all choices of lengths. A different instrument, an adaptive protocol or extra endpoint information is outside this minimum.

## What transfers to the quantum problem?

Mix the two tied preparations equally at either placement. The coarse comparison leaves two possible elapsed counts. If a device uses the H gap as a proxy for the P gap, its additive discrepancy is zero or one contact. The purchase identifies which. Retaining the answer on a random fraction of the copies gives a controlled erasure test. In contact units the best mean squared prediction error for P's count from the tied data is $1/4$, since the conditional mean is 23.5. Retain the purchase bit with probability $q$ independently and this becomes $(1-q)/4$. These are exact design weights. The grants and labels are supplied.

To use that response in the quantum calculation one would have to establish a calibrated duration per count, the same delay law **independent of the incoming quantum signal**, the time POVM and an energy measurement. The grants change the preparation here. These records alone do not establish those hypotheses. In particular the classical prediction error just computed and the quantum marginal transport error ask different questions. Nothing converts the price of the order into rest energy.

Run `python3 -IBS records.py` and `python3 -IBS bound.py` in this directory. The first checks the original archive digests, matches contacts, compares all the purchase prefixes and tests the negative controls. The second encloses the oscillator constant by rational arithmetic. The [original settlement replay](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/calibration/read.py) checks the mounted copies.
