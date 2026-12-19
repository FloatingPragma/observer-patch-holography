# Can the smooth magnetic response predict a later reading?

**1 · Histories.** Use the two [L3 Shuttle deliveries](../circulation/L3.md)
separately. No fresh simulation for this test. Receiver 0 has the shared
survey at its own seal. Check at 1279. The clock at each origin counts
$\pi/(6\log 3)$ per active write. Use aligned origin labels. All data
have served for other questions. This is a new forecast comparison
on those records. No prospective claim about a new settlement.

**2a · Model.** Let $C$ be consistently oriented seam by corner
incidence, $U$ the first 3, 8 or 15 nonconstant orthonormal
eigenvectors of $C^\top C$ and $D$ the diagonal of their positive
square roots of eigenvalues. Project onto $P=CUD^{-1}$. Use at
label $t$ the opening average $Y_t$ for $X_{t-1}=P^\top E_{t-1}$,
transfer $J_t=P^\top f_t$, and imaginary channels for
$H_t=-2D U^\top \operatorname{diag}(s/m)z_t$, the projected
force on this write. Here $s$ orients the stored ring and $m$
is its degree. Take $Q$ from the [real slope channels](../circulation/SMOOTH.md)
over the most recent 32 labels through $t$, with no smoothing
from the future. The operational hypothesis freezes the measured
matrix $K=2D Q D/3$ at forecast start. For each step use

$$
X_t=X_{t-1}+J_t+H_t,\qquad H_{t+1}=H_t-K X_t.
$$

The first equation is the exact proposed balance of the ideal
readings. The second is a new claim. Displaced central phases
alone do not imply that claim.

**Tests.** At horizons 1 and 16 take starts 32, then every
$h+1$ labels through the last complete prediction. Forecast
$(X_{t+h-1},H_{t+h})$ from the two noisy starting readings.
The only additional inputs during rollout are the signed moves
$t$ through $t+h-1$. Hold all later field readings out. At
one step even the current is already recorded. Keep the
observed currents as inputs at 16 steps. Use the endpoint
Gaussian covariance, propagating both initial errors and
including their induced correlations. Never score nonterminal
closing errors. Compare the exact balance without a force
model on the same intervals by summing the measured force.

Test the full rule, no restoring term, reversed restoring term,
a scalar in place of $Q$ with the same mean eigenvalue and the
full rule with all transfers suppressed. For each compute
the joint chi-square and a directional test. Choose the latter
direction by the difference between full and zero restoration
for an auxiliary start at $X_t=$ projected nonterminal close,
$H_t=0$, with the actual subsequent currents. Use these closes
only for this choice and condition on them. Weight by the
inverse covariance of the tested rule. Also test the restored
increment alone with a fixed direction at each write using
all labels 32 through $T-1$. Use $K_t$ times the projected
close to weight the increment. Allow one common multiplier
of the restoring term and report its entire acceptance set,
propagating adjacent error reuse.

There are 12 panels of eleven tests each and six multiplier
comparisons. Allocate 0.01 across 138 comparisons, upper tail
for powers, two-sided for directional scores. Multiple
measurements at 1279 do not increase sample size. Keep
sensitivity controls separate from data.

**2b · Spatial question.** Can this measured derivative
supply the restoring term for a driven wave in the same
angular modes? The forced test does not predict the path
of a charge. A successful reading would still admit a
surface implementation. A failed reading restricts this
closure, leaving room for memory, nonlinear response and
other modes. Neither outcome calibrates depth or proves
a universal coupling to stress.
