# Does disappearing rest mass pay for each transfer?

**On 576 writes the number of pairs stays fixed, yet those
writes supply positive net work to the electric field.** The
sum exceeds five conditional standard errors in each of twelve
settlements when both meters are used. An account that charges
every write solely to the simultaneous disappearance of rest
mass fails this test.

[Plan](PLAN.md) · [Reader](work.py) · [Measurements by label](work.json)
· [Checks](test_work.py) · [Earlier return test](../cycles/README.md)

## 1 · What stays fixed?

Use all twelve unmodified L2 [quiet histories](../quiet/PLAN.md).
Homes 0 and 319 verify the same [delivered records](../records.py).
Each origin counts active writes in reference modular intervals
of $\pi/(6\log 3)$. Group contacts by their origin labels as in
the field update. This grouping alone gives no physical
simultaneity between homes.

A vacancy meeting a double removes one of each. All other
contacts preserve both counts. The losses counted at the two
endpoints agree separately with both population decreases on
every write. Across the twelve starts 461 pairs disappear
on 174 of 750 labels. The other 576 contain 12,420 transfers.

## 2a · How much work do the other writes supply?

In a stationary account with constant rest energies $m_+$ and
$m_-$ in action units, the energy available from the lost
pairs on write $t$ is $(m_++m_-)L_t$, where $L_t$ counts
the losses. Whatever masses one chooses, this is zero whenever
$L_t=0$. Price every signed gain on those labels using the
[two work conventions](../../unison_loom/ACTION.md#work-and-stability).

| Labels without loss | Instrument | Transfer first | Midpoint |
|---|---|---:|---:|
| 576 across complete histories | Opening | 382.60 ± 32.17 | 409.86 ± 20.87 |
| | Loop | 274.06 ± 80.76 | 294.76 ± 81.05 |
| | Joint | 386.06 ± 11.94 | 407.34 ± 10.46 |
| 153 within the first 24 labels | Opening | 178.79 ± 20.50 | 188.94 ± 13.66 |
| | Loop | 177.52 ± 32.08 | 186.20 ± 32.38 |
| | Joint | 156.64 ± 7.68 | 165.96 ± 6.81 |

Each sum combines separate starts externally. Errors are one
conditional detector standard error. The early panel uses the
opening of write 25 for its last measurement. Both instruments
independently clear five errors on the early sums. Loop errors
accumulate over time and the complete loop sums fall below
that threshold. The joint result combines the two instruments.
The early and complete panels overlap.

**One settlement.** On L2-251191, the two receivers identify
82 writes without loss among 99 labels. Using only opening
averages, their estimates are 52.92 ± 10.17 and 50.12 ± 6.58.
Across individual starts, the opening test clears five errors
once for transfer first and six times for midpoint.

**Controls.** For the separate write values, the joint
zero-work tests give $\chi^2=2470.83$ and $3132.61$ on 576
degrees of freedom. Subtracting the independent loop estimate
from the opening estimate cancels the signal. The same tests
then give 565.11 and 572.70, with upper tails 0.619 and
0.531. On labels with pair loss the joint totals are
272.54 ± 8.56 and 269.47 ± 7.69. Their work is excluded
from the tested sum. Their meter records help estimate
the electric signal on adjacent labels.

## Errors across labels

Use the [conditional instruments](../cycles/METHOD.md).
Define $Y_t$ from the next opening average, with the terminal
close for the final label only. No earlier close enters the
price. The final label always loses a pair. From corner
reports $Z$ and actual low-end gains $f$, the independent
estimate is $X=A^{-1}(f-BZ)$ where $A$ takes first differences
from zero and $B$ maps corner readings to kicks. All transfers
enter this balance, including those on writes with losses.

On a mode of $A^TA$ with eigenvalue $d$ and $BB^T$ with
eigenvalue $b$, put $a=13b/25$. The independent variances of
$Y,X$ are $3,3a/d$. Their minimum variance linear combination
is $X+c(Y-X)$ with $c=a/(d+a)$ and variance $3c$.
The gradient component has $b=0$ and contributes 20.44 to
each complete sum from Gauss balance alone.

For any electric estimate $E$, apply the linear map
$E\mapsto f_t\cdot (HE)_t/12$ with $H$ twice the lag for
transfer first or identity plus lag for midpoint. Add
$\|f_t\|^2/12$ for transfer first. Propagate the complete
mode covariance through that map before selecting labels.
The sum uses all entries of the selected covariance. The
vector test uses its inverse. The report floors tiny tail
probabilities at $10^{-300}$. These are exploratory tests
on existing histories with the supplied Gaussian calibration.

## 2b · Consequence for the energy source

Subtracting five errors at each joint endpoint gives lower
limits above 326.34 and 355.02. Whenever both limits hold,
every fixed convex mixture has a sum above 326.34. The two
one-sided Gaussian error probabilities add to less than
$5.74\times10^{-7}$ without assuming independent prices.

This excludes immediate payment solely from lost pairs under
the stated assumptions. Earlier cancellations could fill a
reservoir. Kinetic or internal energy, other fields, apparatus
work or a changing geometry could also contribute. The assigned
work need not equal the change in full nonlinear field energy.
A physical interpretation of the label grouping is an additional
premise. The [Einstein implication](../../../../Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean#L33)
requires conserved total stress and the same source in the
entropy comparison. This test does not establish those premises.

## Replay

The [quiet manifest](../quiet/sample/manifest.json) has SHA-256
`29d3bfdc11fa1de0e9c97343b57899851428d9b0a731b8cc04f033958bfcee9b`.
Run from the repository root. The first command replaces the
report. The second checks the opposite endpoints, a direct
integration of loop errors, the joint tridiagonal solve, a
zero weight control and exclusion of all earlier closes.

~~~sh
python -m model.candidate_laws.unison_shuttle.balance.work
python -m pytest -q model/candidate_laws/unison_shuttle/balance
~~~
