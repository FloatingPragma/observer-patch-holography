# Retrospective test of twelve fixed port directions

**2a · Design.** Use the [Thread phase panel](PHASE_PLAN.md) and the
150 already scored releases visible to home 0 in the first 22 active
writes. Keep the same opening-to-release paths, including like-charge
encounters. Use their last earlier charged moving close. One active
origin interval is π/(6 log 3) in the reference convention.

Compute the hand x propagated from PLUS to that close and detector row
b propagated back to it. Verify |bx|² and indices against the original
forecasts, then verify the delivered signs. For each port s compute
the derivative at θ = 0 of |b exp(i θ H_s) x|². Compare the singular
values and numerical ranks before and after dividing rows by
√(p(1−p)), using NumPy's default rank cutoff. Compare with the same
insertion at preparation and immediately before detection. Check the
derivative by symmetric differences and repeat one setting as a rank
control. The twelve coefficients are common across paths in the
declared OPH frame. No port drive is added to an archived run.

**2a · Recorded signs.** Compare the retained prediction with each of
twelve alternatives. In alternative s independently randomize the angle
uniformly in that same port at each path's moving close. Average over
the three spectral projectors P_s, Q_s and I−P_s−Q_s, leaving the last
eigenspace coherent. Use adverse 10⁻⁷ padding per likelihood term and
log 1200 as a descriptive one-direction threshold for twelve comparisons.
Report every comparison. All settings, signs and the earlier calibration
warning are known. These are retrospective model comparisons at a supplied
instrument, without a new error guarantee, an applied intervention, a
rotating frame or an inference of gauge dynamics.
