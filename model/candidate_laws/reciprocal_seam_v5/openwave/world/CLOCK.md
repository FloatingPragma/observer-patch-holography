# Two neighbours can read a four-stop cycle

**2a · A terminal comparison.** On the [occupied nine](../row_14/README.md)
no individual electric cut changes its probability distribution. Two
holders can nevertheless distinguish the four offsets within each
period. Seats 3 and 5, homes **1557804864** and **1557806464**, sit one
contact from the centre. They share all seven [opening counts](README.md).
Keep their names and use their continuing records from release.

Use the [same registered guide](../baryons/GUIDE.md), stationary line
N or P, held companion, isolation and matched waits. These are simulated
follow-ups with supplied preparations. On each fresh copy compare two
terminal answers at the same offset. Each holder reads its own outgoing
flux in thirds. Count every attempt.

* For X, seat 3 asks for +1 on the side away from the centre and seat
  5 asks for −1 toward the centre. Count joint yes.
* For Y, interchange their roles.

In increasing guide order these events are $(E_2,E_4)=(-1,1)$ and
$(E_3,E_5)=(-1,1)$. Use separate copies for each. No sign or position
record interrupts the motion.

| Arm | Stop | X | Y |
|---|---:|---:|---:|
| N | 0 | .266259526 | .275728835 |
| N | 1 | .275728835 | .275728835 |
| N | 2 | .275728835 | .266259526 |
| N | 3 | .266259526 | .266259526 |
| P | 0 | .170941086 | .290203855 |
| P | 1 | .169591786 | .290203855 |
| P | 2 | .169591786 | .288158108 |
| P | 3 | .170941086 | .288158108 |

## Two calibration dates predict the others

The contacts in order are (6,2), (7,1,5), (4,0), (3), numbered by
left seat. An untouched cut's sharp questions commute with the layer.
On an exact repeating line a single cut returns to its initial law
after its only turn. A fixed pair can change at most twice on the
cycle, so even its full joint law gives at most two distinct readings.
Two pairs suffice here. X can change at 1 and 3, Y at 2 and 4. If
stops 0 and 2 give $(a,b)$ and $(c,d)$, the held predictions are
$(c,b)$ at 1, $(a,d)$ at 3 and $(a,b)$ at 4.

The [calculation](clock.py) agrees through closure within $10^{-11}$
per rate. Between stops 2 and 3 the total variation of the full
$(E_2,E_4)$ table is .02134752 on N and .00679425 on P. Repetition
for arbitrarily many periods uses the exact line premise.

**2b · Identification and limits.** Among all eight arm and offset
combinations, the smallest maximum-coordinate gap exceeds .001349.
With total absolute error at most .0003 in each reference and trial
rate, the correct prediction differs by at most .0006, every other
by more than .000749. This budget includes any preparation drift.
Shuffling the two holders' records across independent copies gives
constant products. Losing the names interchanges X and Y, making N
stops 0 and 2 indistinguishable to the displayed accuracy. This
retrospective comparison identifies an ensemble's offset modulo four.
It supplies no elapsed period count, proper time or single-shot clock.

**15 · Why the mass order stays open.** The paired rates do not fix a
common phase. The same ten stocks occur on both arms. For example,
assigning +.30 radians per period to label 4 and −.30 to label 5
changes the whole-ten price by zero. Removing the different parked
companions changes the N minus P assignment by −.60. This reverses
even the +.523037 comparison [after subtracting the parked link](../row_14/README.md#scope-and-precision).
This is a freedom in allocating a measured total price. Resolving it
requires an independent reference for the companion's contribution.

From the repository root run the [checks](test_clock.py) with
`python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/world/test_clock.py`.
