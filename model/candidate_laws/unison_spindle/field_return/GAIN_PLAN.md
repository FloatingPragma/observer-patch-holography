# Do the hand rates agree with an independent loop and electric reading?

**2a · Observer measurements.** On the same Unison Spindle
and Loom records as the [return plan](PLAN.md), test a
second calibration with no replayed field, link history,
hand sign or assumed wave form in the estimator. This plan
precedes reading the new outcomes. Earlier Level 2 records
helped choose the difference length and overlapping windows.
The final law has not been found.

## The question

Could the observed electric increment after transfers be the
measured loop impulse times a constant factor r at the
sending, inner or outer corners? Allow a separate r per
group. Leave the impulse completely free outside that group.
Compare these factors with the constant hand multipliers
at the corresponding stations. A measured impulse gain can
depend on the force normalization as well as the interval.
An interpretation as the same clock requires both that
normalization and the specified response to elapsed time.

## 1 · Inputs

Use the return sample with a following opening for report
23. Keep the same groups of corners and homes. Check that
each included corner has an owner in its station group.
Reconstruct gains F from both ends of the transfers in that
booking's own appointment order. Check that each side has
the same physical contact as in the placement.

Let C be the signed corner by contact matrix and m the
vector of circuit sizes. Denote the central loop reading
by g = (2 Im A − 3 Im B)/5. For each of the 24 indices t
let e be the electric close and o the mean of the two openings
on the following report. For a series X let D take all twenty
four-report differences X(t+4)−X(t). Let T sum the four
entries t+1 through t+4. Both maps have twenty rows.

## The comparison

For each set of corners R, with time in rows, use

    V = −(Do − TF) C[R]ᵀ / 2.

Remove the mean in each row and column of V. Take U to
be the minimum-norm solution row by row to

    U Cᵀ = −V / 2

with V extended by zero to the other corners. Then U
annihilates arbitrary scalar differences at homes. Verify
both identities numerically. These weights use a separate
opening meter. They can span the shared survey.

Sum over starts and use the component inner products

    A = ⟨V / m[R], T g[R]⟩
    B = ⟨U, D e − T F⟩.

Under the comparison the means satisfy E[B] = r E[A]
conditional on the settings, transfers and opening meters.
The projected impulse outside R cancels. Fixed offsets
also cancel. The two error variances are

    a = (39/25) Σ ‖Tᵀ(V / m[R])‖²
    b = 3 Σ ‖DᵀU‖².

Independent loop and close errors make the covariance
zero. Combine coefficients before squaring because windows
share outcomes. Invert (B−rA)² ≤ z²(b+r²a) for all real r
with z the upper 0.0002 standard normal quantile. Retain
unbounded sets. Allow 0.0004 per group. With the
[single-report supplement](ONSET_PLAN.md) and original
plan the total allowance is 0.0499.

**2b · Shared comparison.** Homes 0 and 319 can both
calculate the same factors after delivery. Use the joint
coverage event to bound ratios of positive factors.
A common multiplier is testable. It leaves absolute proper
time and the separation of the stations open.
