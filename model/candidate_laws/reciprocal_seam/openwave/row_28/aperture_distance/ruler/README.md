# One clock in place of the transverse survey

**A clock carried from emission P to reception Q can set the absolute scale of the [four-flash experiment](../README.md).** It may coast freely, change velocity once at an unknown event and coast again. One elapsed reading and the original dimensionless observations suffice. For arbitrary motion, a total acceleration budget gives sharp bounds. A full acceleration record determines the rate uniquely.

On the Level 202 aperture, a pulse from the loop of observer 0 reaches all four relays after four comparisons and their replies take four more. A hand resolves the extra wait in the delayed control. The angular detector is planar, so it lacks one independent direction for the required tetrahedron. This tests the clock and coincidence requirements without reporting a vacuum rate.

[Replay](read.py) · [Receipt](record.json) · [Checks](test_ruler.py) · [Lean scalar implications](Clock.lean)

## Recover the two clock velocities from the flashes

Keep the four direct null paths in one regular region of constant sectional curvature H² = Λ/3 ≥ 0 with the same vacuum stress reference. Use light-distance units for proper time. Write T for minus the squared ambient chord from P to Q. Recall that the tip openings, relay deflections and frequency ratios give the positive scale-free numbers Sᵢ, eᵢ = L_Pᵢ/L_Qᵢ and C = 1 + H²T/4, and the four normalized barycentric weights λᵢ. Neither angular diameter distance is measured here.

For H > 0 put z = acosh(2C−1). The two velocities tangent to the connecting geodesic at P and Q are

    U*ₚ = H(Q − cosh(z)P)/sinh(z),    U*ᵩ = H(cosh(z)Q − P)/sinh(z).

Use precisely the tip observers who take the frequency and opening measurements as the clock carriers at its ends. Write p and q for their Lorentz factors relative to these velocities. The weighted relay point is ΣλᵢBᵢ = (P+Q)/(2C) in the [waist frame](../README.md#why-the-comparison-works). Its displacement from P is r U*ₚ and its displacement to Q is r U*ᵩ, with r = √T/(2√C). Contract those displacements with the actual clock velocities. Since 4 Sᵢ L_Pᵢ L_Qᵢ = T,

    p = Σ λᵢ √(C eᵢ/Sᵢ),     q = Σ λᵢ √(C/(eᵢ Sᵢ)).

This also holds in flat space with the usual timelike chord. A value below one fails the identification. The factors refer to velocities at the two tips, irrespective of what happened between them.

## One finite duration

Let τ > 0 be the accumulated proper duration of the clock. For C = 1 the inferred Λ is zero because T > 0. In the positive case a freely falling clock has H = z/τ. A single change of velocity is enough to invalidate that formula. Suppose the clock follows geodesic segments of positive duration with just one instantaneous turn between them. Define a = √(p²−1), b = √(q²−1) and denote the two durations multiplied by H by u,v. The turn X has two descriptions,

    X = cosh(u)P + sinh(u)Uₚ/H = cosh(v)Q − sinh(v)Uᵩ/H.

Project orthogonally to the P,Q plane and take norms. This gives a sinh(u) = b sinh(v). The two transverse velocities in that common frame must point oppositely. If either a or b vanishes both vanish and the clock is geodesic on this protocol. Otherwise, contraction with U*ᵩ gives q sinh(v) = cosh(u) sinh(z) − p sinh(u) cosh(z). Hence

    tanh(u) = b sinh(z) / [b p cosh(z) + a q],
    tanh(v) = a sinh(z) / [a q cosh(z) + b p],
    H = (u+v)/τ,           Λ = 3H².

The free segments and endpoint velocity conditions must be established separately. A measured time of the turn would give a check through the fraction u/(u+v). Coinciding endpoint velocities alone cannot prove that the clock stayed free between them.

The [control](read.py) discards the transverse length and makes two opposite endpoint boosts. The four flashes and fifth-ray check give C = 25/16 and p = q = 5/4. The two tangent values are exactly 12/25. Both paths meet at the same X, checked in the ambient coordinates. A duration 5 log(37/13) gives H = 1/5 and Λ = 3/25. Ignoring the motion would give H above 0.26. The same velocity reader recovers the known factors in the four original flat and curved controls. These are exact geometric examples.

## Arbitrary acceleration

For arbitrary motion take a gyroscope frame on the clock and let α(t) be the three measured components of proper acceleration. Let A bound the integral of |α|, counting any instantaneous turns by their absolute rapidities. Then

    sinh²(Hτ/2) ≤ C−1 ≤ cosh²(A/2) sinh²(Hτ/2).

Equivalently H lies between 2 asinh(√(C−1)/cosh(A/2))/τ and 2 asinh(√(C−1))/τ. The free path and a single midpoint turn of rapidity A attain the two extremes when only the duration and budget are specified.

To prove this, put F(t) = H² P·X(t), so F(0) = 1 and F(τ) = 2C−1. The ambient derivatives of the velocity U and spatial frame Eᵢ are

    U′ = H² X + Σ αᵢ Eᵢ,       Eᵢ′ = αᵢ U.

Let Γ(t,s) be the 00 entry of the Lorentz transformation from the last two equations with the H² X forcing omitted, starting at identity at s. Its rapidity is at most the integrated acceleration on [s,t] by the triangle inequality for unit timelike vectors, or by composing boosts. Contract the two equations with P. The initial contractions vanish. Variation of constants gives

    F′(t) = H² ∫₀ᵗ Γ(t,s) F(s) ds.

Thus F(τ) has a series in H². The coefficient of H²ⁿ is the integral on τ > t₁ > … > t₂ₙ > 0 of the product of Γ(t₁,t₂), Γ(t₃,t₄), … . The intervals are disjoint. Each factor is at least one. The product is at most cosh(J), where J is the acceleration in their union, because cosh(x) cosh(y) ≤ cosh(x+y) for nonnegative x,y. This uniform bound proves convergence by comparison with cosh(Hτ). Positive coefficients imply strict monotonicity and uniqueness given a full calibrated acceleration history.

For A > 0 convexity bounds cosh(J) by 1 + (cosh(A)−1)J/A. Under uniform ordered times a fixed instant t is included precisely when an odd number of the 2n independent uniform times fall before t. Its probability is [1−(1−2t/τ)²ⁿ]/2 ≤ 1/2. Integration against the acceleration measure gives mean J/A ≤ 1/2, also for isolated kicks. Each coefficient is therefore between τ²ⁿ/(2n)! and cosh²(A/2) times that number. Summing n ≥ 1 proves the claim. For a single turn the direct result is F(τ) = cosh(u)cosh(v) + cosh(A)sinh(u)sinh(v), confirming sharpness at u=v. Lean checks the scalar speed elimination, turn identity and coefficient bound. The geometric and integration arguments are given here.

## What observer 0 can time

At loop 2 including observer 0 (1597151118) commission a unit circulation and subtract parking. With the [same survey and free step](../flashes.py), the six owners at each of 116, 133, 135 and 139 see zero through comparison three. All four see a positive oriented sum at four. Commission a unit circulation on each responding loop then, or eight comparisons later. Subtract an arm with the same outward pulse and no reply. By linearity this isolates the replies, with zero initial magnetic difference. For each arm all active seams feeding each step have both incident faces in the survey. At the central loop all four individual returns start after exactly four further comparisons. The sums agree with their respective forward readings by reciprocity. The concurrent reply agrees with their sum and the [81 possible words](../README.md) are distinct there.

This is a simulated, booked reply difference. A controller able to trigger a physical reply at zero delay is a separate premise. On matched copies use the [material hand](../../../row_27/charged_wave_ranging/clock_reader.py) at the central reader, commissioned for one radian per comparison. With nine samples per arm the prompt and delayed reading intervals are **7.99370–8.00535** and **15.99416–16.00581** radians. The count calculation uses 2²² trials on each of 36 quadratures and the existing 99% simultaneous bound under that sampling model. Intervals describe simulated carrier phase. The clock duty is supplied, and no physical seconds or acceleration budget can be inferred from that duty alone.

Here P and Q are different appointments of the same reader. This differs from the [two simultaneous receivers](../README.md#a-test-before-trying-to-measure-a-ruler) experiment. There is no attempt to pool their skies. At Q the four distinct calibrated bearings are coplanar by construction. With those bearings, all Bᵢ−Q lie in a three-dimensional linear space spanned by the velocity and the two spatial axes. The further constraint (P−Q)·(Bᵢ−Q) = −T/2 places them in an affine plane. Thus the required relay tetrahedron has zero volume. The clock cannot resolve this deficit. A genuinely three-dimensional sky, frequency and relay calibration, common events and qualified portable proper clock are still needed for this route.

Run from the RER root

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/aperture_distance/ruler
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.aperture_distance.ruler.read | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Clock.lean")
~~~
