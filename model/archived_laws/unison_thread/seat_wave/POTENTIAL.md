# A nonlinear action for the paired comparisons

[Plan](POTENTIAL_PLAN.md) · [Follow-up](PRICE_PLAN.md)
· [Decoder](potential.py) · [Results](potential.json)
· [Impulse readings](IMPULSE.md)

## 1 · One variation, two measurements

The [Loom action](../../unison_loom/ACTION.md) is retained by
Thread. On the same L2-1552002 histories use the changed
transfer d at write 4, signed ring circulation $x=Cd$ and
the calibrated complex coefficients A and B from a single
paired contrast on each ring. Put $w_v=6/m_v$. The [paired
phase prediction](IMPULSE.md) gives a potential

$$
 V(d)=\sum_v w_v\left(1-\frac15\Re
 (A_v e^{ix_v/9}+B_v e^{-ix_v/6})\right).
$$

Only differences are tested. A ring with zero change contributes
zero without a calibration. Compare $V(d)-V(0)$ to the change
of the real trace readings on 5. Use both imaginary traces
independently as targets for the negative kick change r.
Differentiation gives

$$
 r(d)=6(\nabla V(d)-\nabla V(0)),\qquad
 6\nabla^2 V(d)=C^\top\operatorname{diag}(w_v k_v/9)C,
$$

$$
 k_v=\tfrac{2}{15}\Re(A_v e^{ix_v/9})
       +\tfrac{3}{10}\Re(B_v e^{-ix_v/6}).
$$

The factor six follows from the declared kinetic normalization.
A symmetric Hessian at each d permits asymmetric **finite**
cross responses at distinct d. This explains why the
[linear comparison](IMPULSE.md) can fail even when one
potential predicts both sets of measurements.

## 2a · Where the prediction works

The orientation and weights are supplied. Of 154 perturbed
settings, 140 have a calibration at every ring that changes.
The missing 14 settings remain outside the joint prediction.
For all 98 fully covered double swaps, the energy-change error
is below $1.3\times10^{-15}$ and the maximum force-change
error is below $6.2\times10^{-16}$. Expanding only to quadratic
order at zero gives maximum errors of 0.02325 and 0.10355.
This is a numerical comparison with shared errors.

All 98 potential changes are negative relative to their own
baseline. The [follow-up](PRICE_PLAN.md) compares pairs of
covered double swaps once in archive order within each mask.
There are 449 increases and 339 decreases. The same prediction
holds with maximum error below $1.9\times10^{-15}$. Reusing
differences creates no independent trials.

For each of the 45 calibrated rings in its own mask, k remains
positive over the sampled circulation interval. The two trace
moduli cannot exceed 3 and 2. Thus the derivative of k with
respect to x has magnitude at most $13/90$. Bound k between
257 equally spaced points by that constant times half a mesh
width, plus $10^{-9}$ numerical allowance. The smallest lower
bound is 0.04675. This is a local convexity check on tested
directions, conditional on the phase law. It does not measure
the curvature of a spacetime.

## 2b · Does the same price still buy one bit?

The [price plan](PRICE_PLAN.md) counted 13 settings changing
a single gain relative to baseline. One, mask 2 with swaps
171 and 310, actually changed **two** offer pairs. Only 12
meet the single-swap condition. Each leaves the incoming
pair unchanged, changes one gain by one unit and leaves
every other gain fixed.

For these contacts take the mean of the two potentials
minus the value halfway along the central turn. The midpoint
is an analytical reference. Neither a fractional repair nor
a private link reading enters the test. For each block,
a turn by angle θ changes the imaginary trace by
$2\sin(\theta/2)$ times the real midpoint trace.
Since $(1-\cos(\theta/2))/\sin(\theta/2)=\tan(\theta/4)$,
the excess follows from the measured differences alone,

$$
 \frac1{10}\sum_v w_v
 \left[\Delta\Im A_v \tan(x_v/36)
       -\Delta\Im B_v \tan(x_v/24)\right].
$$

Here Δ refers to the two recorded outcomes and x to their
circulation difference. This excess ranges from 0.000521 to
0.002493 in action potential units. The [kinetic excess](../seat_stress/ENTROPY.md)
is 1/48 in all twelve comparisons. The sum ranges from
0.02135 to 0.02333 for the same one bit of uncertainty.
A constant price for the kinetic fluctuation therefore cannot
be transferred unchanged to this larger cost. Recovering
a regional gravitational source still requires its own
energy identification, area and clock comparisons.
