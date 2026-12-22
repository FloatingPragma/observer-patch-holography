# When can the magnitude of a loop detect a transfer?

**1 · Preparation.** Reopen both sealed deliveries at homes 0 and
1279 on each of the six unmodified [L3 histories](../relays/REPLAY.md).
Count the two copies once. These records have been studied before.
Forecast labels 1 to 64 to limit numerical drift. The origin interval
is $\pi/(6\log 3)$ per active write. Address distances count corner
hops. No physical speed is assigned.

**2a · Instrument.** Take the squared modulus of each complex loop
report minus 6. If its noiseless power is $p$, this measures $p$ with
variance $36+12p$ under the specified variance-three quadrature errors.
A scalar phase on either block leaves this distribution invariant.
Noisy quadratures from the actual delivery are the only targets.

At $t=2,\ldots,62$ choose every odd last contact at both homes.
Condition on the prior history, all other offers and the relative
signs of those choices. Reversing all of them is the other equally
likely assignment. It changes only their gains within this write.
Predict the powers at $t+1,t+2$ for those two assignments from
the measured first opening differences and gains through $t$.
No later gain is required. At $t+1$ powers must agree. At $t+2$
the change must be confined to the incident corners and their
immediate corner neighbours. Check both and compare independent
arithmetic, including a one-spacing perturbation of the first
difference. Report differences and sensitivity. Forecasts are
conditional calculations, never alternate observations.

For the delivered and reversed forecasts $p,q$ at $t+2$ use
$w=(p-q)/(36+6(p+q))$. At lag two subtract $(p+q)/2$ from the
measured powers and at lag one subtract the common predicted
power. Sum the products with $w$ across both blocks and all
corners to obtain $X$. The weight changes sign under reversal.
Test invariance of the observed powers by the fair factor
$\exp(\lambda X)/\cosh(\lambda X)$ at both signs of
$\lambda=2^{-j}$ for $j=-4,\ldots,5$. Reserve 1/16 cash in each
nonempty wager, retain only cash for missing readings. Multiply
over disjoint three-write windows and mix the products equally
over rates and the three starting residues. Report separately
the predicted separation in detector noises and the contribution
from nonincident corners. No pooling of histories.

**2b · Calibration.** Using the radial likelihood of each measured
complex trace under the same errors, compare the delivered forecast
at lag two to reversal. Also compare the full prefix to a calendar
omitting all central transfer gains since initialization. The latter
tests accumulated dependence, with no claim to isolate timing.
Use both likelihood directions. Conditional on preparation,
opening differences and guiding errors, the loop report errors
remain fresh. Share 1% over 36 tests (six per history comprising
two randomization tests and two likelihood contrasts in both
directions). A neutral power reading need not be an independent
clock, a gravitational response or a particle.
