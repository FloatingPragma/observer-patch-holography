# How fast do the hands at the two receivers turn?

**2a · Observer measurements.** Use the [same two sets of
receivers](SHAPE_PLAN.md) and their Level 2 settlements.
The field reports agree across Unison Spindle and Loom.
The hands supply separate answers. The final law has not
been found. This plan precedes the scores of the new panel.

## 1 · Which hands?

Name each station by its home address. Take all homes
incident on an internal electric contact of the inner
or outer set. These station sets are disjoint. A triangular
home cannot have two sides with disjoint endpoint sets.

Keep the same preparations with twelve or more active
reports. Use hand readings at indices zero through ten.
Require a previous recorded active reset. Omit the interval
from initialization. Assign the hand to the station where
it turned after that reset and before any crossings on
the final report. Include all its readings at the final
analysers, including transport and stays. Check the reset
interval against the transferred hand history. Use the same
selection for both laws. Input only the trigger mask to
the path calculation. Read the signs afterwards.

## Which free turns fit?

For each station set and law separately test a constant
factor r on [0,2] multiplying both declared free angles per
report. In Spindle the low angle is π/6 and the high one
is (3+√5)π/12. Loom uses zero and π/6. Keep the port,
transfer, reset and binary detector laws. Use the recorded
openings and transfers in the [hand calculation](../clock.py).
Hold fixed the probabilities in the numerator at the
[earlier learned constant angles](../registration/learned.json)
for that law, clipping to [10⁻¹²,1−10⁻¹²].

Condition on the field histories and transaction words.
Use the calibrated independent sign law at reset intervals. For each fixed r the likelihood
ratio has expectation at most one under r. Exclude r
when the log ratio exceeds log 4000. Inverting the test
costs 1/4000 per station set and law. This uses the remaining
0.001 beyond the 0.049 in the three field tests.

Cover the interval by bisection. For a sign with amplitude
Σ c_j exp(−i r f_j), put A_k = Σ |c_j| |f_j|^k for
k = 0, 1, 2. For its observed probability p, plus or minus,
half the absolute second derivative is at most A₁² + A₀ A₂.
At the interval centre take d = max(p, 0.0001). Bound log p
by the tangent at d. For half-width h this gives the joint
upper bound

    Σ (log d + (p−d)/d)
    + h |Σ p′/d| + h² Σ (A₁² + A₀ A₂)/d.

Exclude a whole interval only when the upper bound suffices.
Otherwise split to width 1/1024 or retain earlier if the
entire interval is to be kept. Report the full surviving
cover and the log advantage against the declared rate.
Use a 0.0001 log margin for numerical comparisons. This
is a numerical calculation under the stated instrument
model. It supplies no formal interval certificate for the
floating point replay.

**2b · Scope.** Keep r as the local constant multiplier
of an assumed two-angle calibration. Interval overlap tests
a possible common multiplier. It cannot prove equality of
rates, establish the reference as proper time or assign a
velocity to a waveform shift. Check the two laws separately
even though their field readings coincide.
