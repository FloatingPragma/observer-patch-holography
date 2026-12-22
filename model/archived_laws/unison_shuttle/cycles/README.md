# What does a returning charge owe the field?

**On Shuttle, a charge can come back to the same home with
positive net work delivered to the field.** Homes 0 and 319 can
both make the comparison on each complete quiet settlement.
If a pause means rest, the charge has the same energy at both
ends in any model that assigns energy by sign, position and
velocity. The comparison then calls for a second source of
energy. With a full stationary write required at both ends,
the Shuttle estimates fall short of the
[planned threshold](PLAN.md).

[Measured work](work.json) · [Prices and errors](METHOD.md) ·
[Path reader](paths.py) · [Independent checks](test_work.py)

## 1 · Which charge?

Read the [sealed packets](../records.py) of eight quiet L2
Shuttle starts and their Spindle controls. Each origin numbers
its own active writes, with reference modular interval
$\pi/(6\log 3)$ per write. The three local slots order contacts
without giving a time interval between them. Use their actual
partner addresses. Track a vacancy or double through encounters
with singles. Any meeting with another discrepancy ends the
identification.

Use the [Spindle return rule](../../unison_spindle/three_station/cycles/README.md).
Mark each home where the charge stays through a contact.
The first return to a marked home with another hold after motion
closes the trip. Clear the marks and retain that last hold.
Require every move of the trip to fall strictly between the
first and last active writes. Each move counts at most once
in a panel. The stricter selection marks only homes held over
a complete write. It can group moves into longer trips. The
two selections overlap.

## 2a · How much work?

The table gives work delivered to the field in the
[action units](../../unison_loom/ACTION.md#work-and-stability).
Transfer first prices the source before the loop force acts.
Midpoint uses both ends of the write. The electric estimate
uses opening averages, plus the terminal close for total work.
The joint estimate combines the same data with loop reports
using the central balance. These readings are correlated.

| Law and selection | Trips | Moves | Electric first | Electric midpoint | Joint first | Joint midpoint | Gauss part |
|---|---:|---:|---:|---:|---:|---:|---:|
| Shuttle, hold | 930 | 3,483 | 48.63 ± 17.04 | 76.12 ± 9.93 | 49.42 ± 5.12 | 65.66 ± 4.15 | −0.70 |
| Spindle, hold | 442 | 1,936 | 75.98 ± 12.70 | 65.60 ± 7.97 | 60.08 ± 4.30 | 63.52 ± 3.73 | −0.14 |
| Shuttle, whole write | 25 | 182 | 10.09 ± 3.89 | 6.75 ± 2.36 | 4.03 ± 1.25 | 3.91 ± 1.05 | −0.16 |
| Spindle, whole write | 14 | 133 | 3.55 ± 3.33 | 8.16 ± 2.21 | 5.69 ± 1.28 | 7.71 ± 1.14 | −0.03 |
| Shuttle, all transfers | — | 14,236 | 467.01 ± 33.44 | 478.34 ± 21.31 | 453.51 ± 12.11 | 464.25 ± 10.62 | 51.20 |
| Spindle, all transfers | — | 11,050 | 598.89 ± 29.21 | 546.26 ± 19.69 | 561.78 ± 11.22 | 533.93 ± 10.20 | 54.25 |

Each row sums eight preparations externally. Errors are one
conditional detector standard error. The laws share random
streams. Total work includes encounters that end a track,
with 647 active write labels across Shuttle and 547 across
Spindle. These totals cover different numbers of transfers.

**Single histories.** On Shuttle L2-121093 the two receivers
can compare 117 trips with holds. Joint work is 9.54 ± 1.79
and 8.31 ± 1.43. Six of eight Shuttle histories exceed five
standard errors at midpoint, two at both prices, using the
joint estimate. The direct electric estimate alone reaches
that threshold on the external sum for midpoint only.

**Independent loop control.** On Shuttle's 551 two-move
returns the loop readings alone give 5.01 ± 2.45 and
10.30 ± 1.79. The electric readings alone give −5.32 ± 9.58
and 4.81 ± 4.95. Of these four single-instrument estimates,
only the loop midpoint clears the threshold. Across all single
histories and selections, every tested difference between
independent instruments is below 3.03 standard errors
in magnitude.

## 2b · Does the charge supply a conserved source?

The last column is the work on the gradient part of the
electric signal. Gauss balance fixes it from charge changes.
On closed trips the contribution of the returning charges'
own gradient sums to zero. Other transfers contribute −0.70
on Shuttle's hold selection. Subtracting the full gradient
leaves **50.12 ± 5.12 and 66.36 ± 4.15** of joint work on the
circulating part. The discrepancy survives that subtraction.

If a particle alone pays the assigned work and supplies no work
on holds, its loss on a round trip should equal that work.
The same rest energy at both ends would predict zero. This
account fails for the hold selection under the stated
assumptions. Internal storage, work by other sources, motion
during a hold, a changing geometry or a different energy
calibration could alter the prediction. Neither price is an
exact conservation law for the nonlinear field.

The [Einstein implication](../../../../Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean#L33)
uses a conserved total stress shared with the entropy comparison,
a null balance and a physical scale. These readings identify
a cost that the proposed account must cover. They do not supply
the stress or confirm a gravitational or particle interpretation.
One discriminating test would measure an independent change of
internal energy and predict the signed work of a withheld trip.

## Replay

Run from the repository root. The first command replaces
[work.json](work.json). The second checks local paths, electric
and loop readings, the independent charge solve, the joint
weights and exclusion of earlier closes on fixed transactions.
The [manifest](../sample/manifest.json) has SHA-256
`d98f9f641a3edb31a84e1ee5315ad653f20b54c4e540db47fe5765bb235d4af5`.

~~~sh
python -m model.candidate_laws.unison_shuttle.cycles.work
python -m pytest -q model/candidate_laws/unison_shuttle/cycles
~~~
