# When do the intercept, the lowest line and the total cost differ?

## Can a change of route affect the lowest line?

Use the high-drop output on each side. The [ring comparison](controls.py)
puts four outer banks on a circuit, with a middle bank on each edge.
In the basis with the middle tips reversed, edge j compares
Uⱼ xⱼ with xⱼ₊₁. Each U is one of two perpendicular half turns
P,Q built by the [charged path rule](../port_crossings/JUNCTION.md).
This comparison supplies the ring wiring, a coherent launch and
the simultaneous contact terms. It tests the readings on that
construction. It supplies no spherical embedding or complete
field and control bill for a ring.

For both charges the ordered product is +I on PPQQ and −I on
PQPQ. All U commute with the same outer M. Set F₀ = I and
Fⱼ₊₁ = Uⱼ Fⱼ. Then xⱼ = Fⱼ v exp(ijθ)/2 closes when
F₄ exp(4iθ) = I. These four discrete phase modes give a
complete basis by the unitary change of frame. On each, the
squared difference of the two ends of an edge contributes
the eigenvalue

    λ = |1−exp(iθ)|² = 2−2 cos θ

to the squared incidence operator. Thus a line r becomes
±√(r²+s²g²λ) at bridge setting s. The lowest λ is zero
on PPQQ and 2−√2 on PQPQ. Filling the negative lines gives
96 stocks. The table compares the calculated minimum price
of stock 97 with a separate motion reading.

| Turn order | Lowest addition at full strength | Phase increment for motion | Price from motion | Gain assuming λ = 2 |
| --- | ---: | ---: | ---: | ---: |
| PPQQ | .157667 | π/2 | .157667215 to .157667221 | .785398163 to .785398164 |
| PQPQ | .621451 | π/4 | .157667215 to .157667221 | .425054422 to .425054424 |

For motion start with the four middle banks full and the
outer inputs empty. On additional copies distribute the
selected charge with the above xⱼ before the release.
No projection onto the negative lines enters the preparation.
The moving background cancels in the matched difference.
Sample one of 96 middle seats uniformly across the four banks.
Measure at the [single-spaced stops](MOTION.md) at two strengths.
Use 2³⁸ synthetic draws per marginal. The radius on the excess
is 192√(log(2048/.01)/(2·2³⁸)) + 10⁻⁶ at family risk .01
for fewer than 1024 marginals.

Since the coefficient of s² cancels in the intercept, both
orders recover m. Treating the slope as 2g² on both would
give the wrong gain on PQPQ. A bridge setting alone cannot
substitute for the receiver's measured spatial mode.

## Can an unobserved colour change the work?

The [two-charge response on v4](https://github.com/FloatingPragma/observer-patch-holography/blob/efc427d2d76b2438247293c60625422fb937264d/model/candidate_laws/reciprocal_seam_v4/openwave/row_23/bias_response.md)
tests which motions determine a price. Consider a separate
terminal control with a single colour on two seats. Use the
left charge and give the colour a cut reading 3n−y in thirds,
with n the admitted excess (0 or 1) and y the far colour
occupation. The orientation counts the added lower on the
receiver side. A rightward colour transfer reduces the
outward reading by one. This control assumes the stated
exterior and cut in each fixed sector. It tests a missing
term in the work account. It does not derive that cut from
the source or reuse its calibration as a measurement.

The additional generator at fixed n is

    Kₙ = g(I−X) + z diag((3n)², (3n−1)²),

where X swaps the colour seats. It acts on a separate factor.
All guide records at fixed n agree with those without Kₙ,
even after a phase impulse on the guide. On a sharp colour
input y the extra work between sectors is z(9−6y), hence
1/12 or 1/36. No change of the guide-only reader can recover
the difference.

| Initial y | Field contribution at count two | Odd contact contribution | Total |
| ---: | ---: | ---: | ---: |
| 0 | .027818 | .055515 | .083333 |
| 1 | .083293 | −.055515 | .027778 |

The colour observer can compare both position probabilities
and the odd exchange rate on each sector. Adding the two terms
recovers the initial cost because each Kₙ is conserved. The
[checks](test_controls.py) use counts 0, 1, 2, 54 and 108.
The entries are exact-model calculations rounded to six places.
A coherent comparison of the two sector alternatives would
also acquire the diagonal overlap of exp(iK₀t) exp(−iK₁t)
on the colour input. The two predicted lags differ by less
than .00001 radians at count two and more than .03 at count
one. Such a comparison needs a coherent matched counterpart
for the charge. The guide-only records do not supply it.
