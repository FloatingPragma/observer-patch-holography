# How accurately do we know the correlation and the price?

[Observer experiment](README.md) · [Stationary solver](../joint_price/SPECTRUM.md) ·
[Response errors](moments.py) · [Scalar identities](Remote.lean) ·
[Counts](readout.py)

## Error of a prediction on the lowest line

Use the real normalized trial vector y, its energy E
and T = H−E. Let P project onto the computed space.
The [full residual](../joint_price/SPECTRUM.md) r = Ty
includes the unrepresented modes and the occupation
ceiling. Write the true ground ray as w = cy+u with
u orthogonal to y, c ≥ 0, ‖u‖ ≤ η and δ = E−E₀
bounded by the spectral calculation. Then

    Tu = −δw − cr.

For a real symmetric contraction O preserving the trial
space put a = ⟨y,Oy⟩ and b = (O−a)y. We need the mean
of O. Obtain a test column z by approximately solving
(PTP+yyᵀ)z = b on P and removing its component along y.
Verify its defect d = ‖Tz−b‖ including the [leakage](../carrier_test/flight.py)
outside P. Symmetry gives

    |⟨u,b⟩| ≤ ηd + ‖z‖(δη + ‖Pr‖),
    |⟨w,Ow⟩−a| ≤ 2|⟨u,b⟩| + (1+|a|)η².

The first line uses z perpendicular to y. The second
expands the quadratic form about y. This estimate uses
the verified defect even if the linear solver converges
slowly. Apply it to each position sign, their product
and the average of both transported exchange signs.
The supplied common field and its independent copies
are evaluated separately.

For a product O of position signs on a nonempty set S,
let X be the average of the corresponding exchanges.
The static and oscillator terms commute with O and
each exchange in S anticommutes. Thus

    TOy = Or + 2g |S| OXy.

Test against u. In the first term of ⟨Tu,Oy⟩ the factor
multiplying δ is at most one. The second involves only
Pr. This gives another estimate

    |⟨u,b⟩| ≤ (δ + ‖Pr‖ + η‖r‖)/(2g |S|) + η‖(1−X)y‖.

The replay retains both bounds. It uses seven contraction
steps and five occupations at full exchange, eight steps
and five occupations at half exchange. The [pulse check](SLOPE.md)
retains the earlier half-rate comparison. The scalar
proofs cover the displayed identities on their stated
hypotheses. The numerical residuals use floating point
arithmetic without a roundoff certificate.

## Recover the three prices from records

Let p be the four placement frequencies, including every
successful activation. Write x, y, z for the measured
means of the first and second position signs and their
product, with + at the root and − at the tip. Then

    C = (z−xy)/4 = p₀₀p₁₁−p₀₁p₁₀.

With simultaneous sign errors r₁,r₂,r₃ the absolute
error is at most (r₃ + |y|r₁ + |x|r₂ + r₁r₂)/4.

Measure the four [held prices](PROBE.md) from blank.
The mean static cost is the dot product of p with
those prices. Expand their midpoints on the constant
and the three sign functions, each coefficient being
the signed sum divided by four. The cost error is at
most the largest bin radius plus the sum of the three
absolute nonconstant coefficients times their sign
errors. No sampling error multiplies the constant.

On a separate bank select either exchange with equal
probability and read its sign. An odd frequency q gives
mean exchange price 4gq for both contacts together.
Subtract this and the mean static price from the debit
for loading 00 and then activating both contacts.
This leaves the mean transverse oscillator energy, with
the vacuum at zero. Reverse the endpoints on each
subtraction. The measurement of exchange destroys
information and uses different copies from the probe.

## What do the count limits cover?

The replay uses seed 11941205, multinomial and binomial
draws on the numerical centres, a separately projected
electric response and the [three-sign decoder](detector.py).
It illustrates possible reports. It does not generate
trillions of individual histories. Compare those reports
with the line bounds separately.

For N independent accepted copies use the sign radius
√(2 log(80/.005)/N) for each of the 36 position means
and four exchange means across both rates and both
fields. Add twice the [decoder error](PROBE.md) to
each position radius. For the 24 weak-phase frequencies
use √(log(48/.004)/(2N)) plus the decoder error.
These are two-sided Hoeffding bounds followed by a
union bound. With 128 attempts at the first responding
activation setting the miss probability is at most
(1−.975)¹²⁸ per joint preparation. The [calibration
miss bound](PROBE.md) covers the original loads and
additional probes. Conditional on the specified paid
preparations and instrument bounds, simultaneous
coverage for actual independent samples exceeds 99%.
The replay uses the full intervals of possible debit
bins. Report an unresolved scan as a failure. The
complete cost of repeating refused attempts, supplying
matched clocks and resetting the controller remains
outside the quoted energies.
