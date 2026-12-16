# Two held charge probes

Use the [fixed matching](PLAN.md) at L = 4, with n = 64
and 46 comparison intervals. For the neutral stencil use
all sixteen measured moves on the regular continuation.
The electric price comes from the signed beat comparison
on [returned AB and BK](../frames/CLOCKS.md). Use its midpoint
for each home. The [calculation](forecast.py) predicts the
two real numbers Re and Im below. The allowed absolute error
is .00054 per component at rest and .00050 in motion, rounding
out over the two independent calibrations and this table.

| Pitch | Launch | Re | Im |
| --- | --- | ---: | ---: |
| Rest | B | .289921 | −.956506 |
| Rest | A+B | .151406 | −.499519 |
| Mixed | B | −.194681 | −.831571 |
| Mixed | A+B | −.117640 | −.502491 |

The first tag and the constant component over the 64 residues
enter both normalized probes. Use the same charged addition
versus storage as in the [uniform comparison](../LIMIT.md).
Retain failures and all harmonics. Sample both quadratures at
2⁴⁴ trials each, stream 30 per home, with the [existing
frequency allowance](../frames/meter.py). Test whether the
uniformly reduced price or a flat matching passes these same
windows. These predictions test the implementation and the
approximations on a designed law. They do not predict outcomes
of a pending Collider run.
