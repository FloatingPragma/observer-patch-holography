# Two appointments close the sensitivity gap

**At least one of any two consecutive positive appointments gives a lower bound above 0.00060 on the joint test.** This works however long the observers have waited, provided the calibrated free law, continuing clocks, preparation and error budgets hold. One fixed appointment has no such guarantee. It can fall arbitrarily close to a return.

Use the [same ordinary opening](../README.md) and the 26 outside pairs on fresh simulated Level 1 copies, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Repeat the complete sign and sharp-address tests centred at n and n+1. The outside readings span four successive appointments from n−1 through n+2, with one invasive measurement on each copy. Keep all outcomes. The larger of two separately valid deterministic lower bounds suffices. This gives an operational guarantee for a stationary charge sharing quantum information with radiation. It does not require seeing a material object move.

[Exact checks](check.py) · [Receipt](guarantee.json) · [Lean inequality](Bound.lean) · [Error and frozen-field controls](test_window.py)

## What the first reading proves

Write dₙ=(Rⁿ−I)α in the [calibrated comparison](../PROOF.md). The magnitude of the difference between successive displacements is exactly ‖d₁‖ because R is a free rotation. Thus for z=‖d₁‖², u=‖dₙ‖² and v=‖dₙ₊₁‖² we have z≤2(u+v). At least one of u,v is at least z/4.

Rational elimination on the measured increments gives 2J−K and 47K−50J positive definite. Hence each cosine is between 1/2 and 47/50, so each sine exceeds 0.34. In the [electric write formula](../../quantum_flight/PROOF.md), columns of U divided by √k are orthonormal. The squared projection weights of a unit seam sum to at most one. For a three-unit transfer, the squared displacement on each line is its projection weight times 9σ/(2 sin φ), σ=h/κ. Therefore u, v and z are at most 4‖α‖²≤18σ/0.34<1 over the entire [scale interval](../../../row_23/pulse_scale/README.md).

The [wide detector](../outside.json) has ideal value f(u)=u exp(−u)/4 under the ordinary launch assumptions. This increases up to one and f(z/4)≥f(z)/4. The first measured lower bound is 0.002440841. The better appointment therefore has ideal value above **0.000610**. The scalar implication is checked in Lean. It requires no minimum spacing between frequencies or assumption that a finite list of observed waits covers the future.

## Allowing the errors to change independently

Use the [full three-matrix formula](../outside.py) on separate copies. For each central appointment the field `three_products` can supply the three distinct upper triangles in chronological order. In the simulated stay branch all three are identical. Each real input can err by ε=10⁻⁹. Assume the same exact impulse calibration and numerical allowances as the [array derivation](../PROOF.md). Let l,h be the lower and upper scale endpoints and ρ=h/l−1.

For W₀=diag(√(2s)) Vᵀ let w be the row absolute sums. By Cauchy–Schwarz, ‖w‖²≤26 tr(W₀ᵀ W₀)≤52 tr(K⁻¹)=52×67689/80<44000. The error on the unscaled correlation norm is below 3.5×210 ε. The unscaled sum of squares costs at most 5×44000 ε. Count both errors twice, once for adverse inputs and once for the subtractions in the lower endpoint.

* The true correlation norm is at most 1/2. Its squared value loses at most ρ/2 + 2√h × 3.5 × 210 ε, since the norm and its reduced value sum to at most one.
* The stay-weighted number vanishes. Its computed upper endpoint is at most 6.5ρ + 2h × 5 × 44000 ε + 26ε + 2×10⁻⁷. Here 6.5 is 26p₀/2. Multiply by at most 1/2 + 2ε. The separate diagonal check costs at most ρ/2 + h × 44000 ε + ε, below 10⁻⁵.
* Include 2×10⁻⁷ for the final numerical comparison and 10⁻⁹ for downward rounding. The combined loss is below **0.00001**. A separate rational check bounds it by 0.000006052.

The prescription uses model expectations with deterministic absolute errors. It does not fix the number of physical trials needed. An unread address copy, a frozen step or an uncontrolled clock can invalidate the inference. The distant station alone has no two-appointment guarantee.

From RER run `.venv/bin/python -B model/candidate_laws/reciprocal_seam/openwave/row_04/joint_birth/paired/check.py`. The parent test command covers this directory. In the parent Lean command substitute `paired/Bound.lean` for `Bound.lean`.
