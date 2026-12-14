# Can a shift of both zeros rescue the slower probe?

**No, on either measured arm.** Allow independent, constant shifts of pitch and signed velocity, as well as arbitrary positive changes of units. For each arm separately the six readings still exclude every curve

    v(k) = d + g(k−s),       g(z) = c z / √(C+z²),       c,C > 0.

This checks one proposed interpretation of the local charge current as group speed on a single massive branch. The bound does not identify a body in free flight or exclude a different dispersion, a nonlinear momentum calibration, an additional force or a different tracer.

## 2a · What the observers compare

Use the [two-count experiment](timelike_probe.py) and its [record](timelike_probe.json). Observer 1239 compares the change of its hit probability from one to two local counts on fresh copies, multiplied by five for the five-cell preparation. Two spatial fringe readings on a separate launch give cosine and sine after the same gain and subtraction of one. Use the continuous pitch branch about zero selected by the positive cosine. A common turn offset is already allowed. Separate unknown winding numbers per setting would lose this comparison.

For each arm use three positive pitch centres x=(a,2a,4a), each with both directions. Multiply the negative direction's pitch and velocity by −1. Each reading then lies in its own box

    xᵢ ± e,       yᵢ ± f,       e = 5.2×10⁻⁸,       f = 1.01×10⁻⁷.

Here yᵢ is the printed forward current. The [rational check](test_timelike_offsets.py) verifies the boxes from **both** signs of the raw fringes and terminal hits, allowing 10⁻⁸ absolute error per probability. It brackets the sine by the degree 9 and 11 alternating sums. The printed pitch and current merely locate candidate boxes. No equality of magnitudes across directions or independence of errors is required.

| Arm | a, approximately | Largest allowed absolute pitch shift, upper bound | Remaining departure, lower bound |
|---|---:|---:|---:|
| −1 | .017685992 | 1.409×10⁻⁷ | .000802 |
| 0 | .053108856 | 2.006×10⁻⁷ | .007987 |

The shift bound is a necessary condition for a fit. The departure must be zero for such a fit.

## Why the unknown shifts cannot hide the discrepancy

By reflecting both axes one may take s≥0. On positive pitch magnitudes the reflected negative and forward traces are

    H(x) = g(x+s)−d,             J(x) = g(x−s)+d.

Both increase. H is concave for positive x because g′ is even and decreases with absolute argument. Write xᵢ⁺=xᵢ+e and xᵢ⁻=xᵢ−e. Use the slope bounds

    L = (y₂−y₁−2f)/(a+2e),       U = (y₃−y₂+2f)/(2a−2e).

The slope of H over [x₁⁻,x₂⁺] is at least L, so H′(x₁⁻)≥L. Over [x₂⁺,x₃⁻] the slope is at most U. The records give L>U>0.

**Large shifts.** If s≥a−e then |x−s|≤x₁⁻+s from x₁⁺ to 2.9a, as a>10e. Thus J′≥L over that segment. Its rise is at least (1.9a−e)L, already greater than y₃−y₁+2f on each arm. The two outer boxes rule this out.

**Small shifts.** Take e<s<a−e. First,

    H(x₁⁻)−J(x₁⁺) = H(x₁⁻)−H(x₁⁺−2s)−2d ≥ (2s−2e)L−2d.

On that interval the absolute argument of g′ is at most x₁⁻+s. At the other end,

    H(x₃⁺)−J(x₃⁻) = H(x₃⁺)−H(x₃⁻−2s)−2d ≤ (2s+2e)U−2d.

Indeed x₃⁻−2s≥x₂⁺, so the rightmost part of [x₂⁺,x₃⁻] has average slope at most U by concavity. Extending rightward preserves that bound. Monotonicity and the measurement boxes put the first difference at most 2f and the second at least −2f. Eliminating d gives

    s ≤ S = [e(L+U)+2f]/(L−U).

Since S>e this also covers s≤e.

**Final comparison.** At each pitch average the two reflected velocity readings. The d terms cancel. The average lies in yᵢ±f and, by continuity, equals g at some pitch in xᵢ±(e+S). Write Xᵢ and Yᵢ for the inverse squares of that pitch and speed. The proposed curve requires Y=(1+CX)/c², hence

    Y₃−Y₂ + (X₂−X₃)(Y₁−Y₂)/(X₁−X₂) = 0.

The pitch boxes are disjoint and positive. The expression is separately affine or fractional linear in each variable with positive denominator. Its extrema over the six intervals occur at corners. All 64 corners give the positive lower bounds in the table. A synthetic massive curve with both offsets admitted in either sign passes the same test.

This exclusion uses the stated detector and calibration error budget. An additive velocity shift permits an instrumental bias. A change of inertial frame would require a separate transformation of the measured quantities. The [volume implication](timelike_volume.md) remains conditional on its own probe hypotheses.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_timelike_offsets" "$m.test_timelike_probe"
~~~
