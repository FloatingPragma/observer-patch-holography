# Measuring exchange even when two return phases stay fixed

**The two phases at holder 2 can both stay fixed when either component
of the steady exchange changes.** Keeping the two strengths as well
recovers the whole exchange profile in the matched family. The readings
measure that source under a calibrated preparation. A change in proper
length would require a separate comparison.

[Rates and weights](fringe_source.json) · [Decoder](fringe_source.py) ·
[Interval proof](test_fringe_interval.py) · [Checks](test_fringe_source.py)

## 2a · What is kept

Use the [two coherent turns](../row_27/turn_phase.md) at 1235,
Level 202 r13952, seed 2026120202, shot zero, release
`20261203-electric-seams-v1`, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The archived names and priorities support simulated follow-ups.
On separate copies 1370901768 records the joint rate of a successful
charge check and a return. Use turns at 1370901816 and 1370899716,
respectively. Turn 1 uses local counts 8,9,12 and turn 3 uses 7,8,11,
including waits. Keep the preparation, charge reference, pulse bookings,
clock matching and blank of that experiment. Never write the intervening
charge outcome on these copies.

For each turn form C=(r₀−r₂+i(r₋₁−r₁))/1.6. Keep all failures.
Divide the high minus low contrast by the **complex** C of the I/20
blank. Put the real parts from 21,23 above their two imaginary parts.
Let W map the four signed [changes F,R,V₀,U](charge_profile.md)
at their stated scales to this column. On separate neutral replicas
the targets c,b,Q multiply those same four coefficients by

    c = (1,0,0,0)/2048,   b = (0,1,0,0)/4096,   Q = 2c + 4b.

The active guide with the visitor differs from the neutral source guide.
The comparison concerns their common initial preparation.
Replaying the 280-word evolution with 192-bit interval arithmetic
puts det W between 1.24410 and 1.24411 times 10⁻⁹. The deposited
weights multiply the desired rows by W⁻¹. The [rate file](fringe_source.json)
also gives the equivalent eight coefficients on joint frequency contrasts.

## How a source change can hide

The two imaginary rows on V₀,U alone have determinant between −.00041336
and −.00041335. For any F,R there are therefore two control coefficients
that make both imaginary contrasts vanish. Divide by the sum of the
absolute weights. Use the indicated sign with that probability on
one arm and the reverse sign on the other. Both are positive preparations.
Each normalized fringe is then real on both signs, of the form 1±x/2.
The measured magnitudes keep both positive, so the **entire phase
difference** vanishes, including at finite contrast.

| Signed lottery F,R,V₀,U (rounded) | ΔQ | Relative change in magnitude 21,23 |
|---|---:|---:|
| .267576,0,.442718,−.289706 | .00026131 | −.001279,−.001164 |
| 0,.507346,−.305685,.186969 | .00049546 | +.000691,+.000948 |

Use the full weights, not the rounded versions, for cancellation. In
the reverse control U changes both phases at fixed Q. Losing coherence
at the turn erases C itself. These controls exclude a ruler that equates
the phases alone with the exchange profile.

## Sensitivity and a reserved combination

The fixed mixture (2,−3,1,−2)/8 predicts Q=−1/8192 and both local
changes. An independent evaluation on the neutral preparation agrees
to within 10⁻¹². This is a linearity check on the same response table.
The error gains on the **subtracted** raw rates are below 339,543,2848
for c,b,Q respectively. Double these for an error per individual arm.
With all other errors zero, 2·10⁻⁸ per rate would resolve the sign of
this Q. No such detector precision is claimed.

A fixed complex gain divides out against the blank. Relative phase drift
between signs survives. At the blank a small drift of ε radians on 21
alone produces about −1.431ε of apparent Q. About 85 microradians
can mimic the reserved signal. Interleave blanks, signs and settings
at matched appointments and bound residual drift independently. The
[optical comparison](radar_clock.md) also needs an independent proper
distance, source calibration and fixed-volume response.
