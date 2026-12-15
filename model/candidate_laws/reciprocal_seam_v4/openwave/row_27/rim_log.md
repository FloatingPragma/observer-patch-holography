# An entropy reading from one rim clock

**One nonlinear score of a return interval gives ln d in expectation for every spin dimension d.** It uses no spin label, fitted gain or change of radius. A second, fixed-bearing timing test shows why the score alone cannot establish a geometry change.

[Conditional predictions](rim_log.json) · [Calculation](rim_log.py) · [Checks](test_rim_log.py) · [The mean-time test](cap_delay.md)

## 2a · A fresh pulse on a fixed rim

Use the [two independent drives](../row_26/two_units.md) at the end of the five-write sweep on GHI or BFA, waits included. Level 202, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [two spin readings](../row_26/angular_caps.md) on each group and its complement, with independent continuous frame rolls, give a separation θ. Conditional on d the fraction s=sin²(θ/2) has density d s^(d−1).

Take G as sender (B at the other end). By spherical symmetry put the first reported direction at the sender and select a rim respondent by the second direction in the same rotated frame. Supply an independently calibrated correspondence to physical bearings, a stationary sphere, a tagged pulse and an immediate reflection. Record half the round trip τ on the sender's own clock. Neither routing nor later comparison time enters this interval. Repeat for coincident and antipodal bearings and normalize

    y = (τ−τ₀)/(τ*−τ₀).

Supply fresh uniform bearings for reference. This is a separate control from the unperturbed singlet. Keep all attempts. The predictions require resolved replies throughout. Unidentified losses would need their own calibration. These are conditional calculations. The colour records supply neither the respondents nor the clock intervals.

## 2b · A radial calibration before the drives

For a direct de Sitter chord at radius r and horizon L, let q=√(1−r²/L²), b=acosh(1/q). The [chord formula](cap_delay.md) gives

    y = asinh(sinh(b) √s)/b,     s = [sinh(by)/sinh(b)]².

Under uniform bearings s is uniform. Hence the fraction u returning by y=1/2 is 1/[4cosh²(b/2)] = q/[2(1+q)]. Fix q=2u/(1−2u) before using the source data. At r/L=.8 this predicts u=3/16 and a held right-angle return **y=.7649194305**. A common positive clock gain and constant offset cancel. The ratio does not set the horizon in seconds.

Transform each y to s and record K=−ln(−ln s). Since T=−ln s has survival probability exp(−dT), the distribution of K is its uniform-reference distribution translated by ln d. Subtract that reference mean. This proves the stated identity, including all mixtures by linearity. It is unique up to null sets among integrable scores of s having the same absolute means for **every** positive integer d. Their differences integrate to zero against all polynomials. Four dimensions alone do not give uniqueness.

The mean difference from the uniform reference is .82830222 nats on the blank. The two local drives shift it by **+.000115525 and +.000183102**. The opposite end's drives give zero here. These are the unresolved entropy slopes. The logical ones have opposite signs at the uniform triple. The direct *mean time* fails this comparison at every radius.

**A discriminator.** For any strictly increasing repeatable delay curve, replacing the spherical inversion by the uniform-reference cumulative fraction at the measured time returns s exactly. The entropy comparison still passes if that reference follows a changed delay curve. For instance, change the argument of the chord formula from s to

    s + s(1−s)(s−3/16)²/6000.

This is increasing and preserves both endpoint times and the half-time calibration. At the same radius the right-angle pulse now gives .7649219713. Total errors below 10⁻⁶ per normalized reading distinguish these curves. This is a detector or propagation control, not a proposed change of v4. The entropy predictions above hold the chord law fixed. **They require no delay change at any fixed respondent.**

## Near the horizon the raw clock deficit suffices

For a fixed r take D=(τ*−τ)/(Lq) in proper units. With a=q²/(1−q²),

    D = ∫ₛ¹ (1+a/x)^(−1/2) dx/x,
    0 ≤ ln(T/D) ≤ ½ ln(1+a/s).

The bound decreases with s, so the uniform reference gives the largest upper bound on its mean. Subtract the uniform mean of −ln D. The resulting mean differs from ln d by at most

    [(1+a) ln(1+a) − a ln a]/2.

The unit Lq cancels in this subtraction. At q=.001 the bound is below .00000741 for every d. At q=.6 the raw deficit gives .62812 instead of ln 2. The limit needs increasingly precise time readings as physical intervals shrink.

## Finite resolution

Clip T to [ρ,M]=[10⁻⁶,14] before taking its log, including both endpoints. The two omitted mean tails cost at most dρ and exp(−dM)/(dM) by integrating the exponential law. For d≤4 the total is below .0000041. For an absolute error ε in inferred s, monotonicity brackets the clipped score by its translates through ±ε. Integrating either one-sided difference against density at most four costs at most 4ε ln(M/ρ). Thus ε=10⁻⁷ costs under .000011 per mean including clipping. Near q=.6, errors below 3×10⁻⁹ in u and y suffice since |db/du|<11, |∂s/∂b|<2.6 and |∂s/∂y|<3.7. Add sampling and systematic errors separately. Two aligned twelve-direction panels give positive endpoint masses and fail the clipped test. Continuous rolls matter.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.rim_log` at repository root.
