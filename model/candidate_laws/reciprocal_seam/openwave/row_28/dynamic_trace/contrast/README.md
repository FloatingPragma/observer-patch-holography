# One free shell, one clock and two area ratios

A group of observers at rest on one round shell release their test clocks.
At two later ages they compare the shell's area with its starting area.
**These two ratios and their proper times determine Λ** on the specified
spherical vacuum branch whenever the shell moves. The enclosed mass
can be unknown. Even the area unit cancels. A third observation tests
the result.

There is also a way to use differences alone. Take the **five-sixths
power of each area ratio before subtracting**. The fourth derivative
of the difference at release equals Λ times its second derivative.
This survives subtraction of a common background. It requires control
of a higher derivative than the [two-shell acceleration test](../README.md).

[Scalar proof](Contrast.lean) · [Reader](read.py) · [Level 202 readings](record.json)
· [Independent controls](test_contrast.py)

## Which observers and which release

Use the spherical vacuum domain and [stress convention](../../volume_readout/VACUUM.md)
of the [two-shell calculation](../README.md). The test clocks move
radially in free fall. Their synchronized elapsed proper times, in
light-distance units, label the sections on which they combine area
readings. They start with zero radial speed at a common areal radius
r₀. The annulus swept by the clocks must have constant mass length M,
no intervening matter or flux, and no support forces. These conditions
must hold through the measurements. The angular labels follow the same
clocks. No universal simultaneity or absolute area scale is needed.

On the Kottler branch f = 1−2M/r−Kr² with K = Λ/3. For a radial
geodesic the conserved Killing energy gives r′² = E²−f. The radial
geodesic equation gives r″ = −f′(r)/2 also at the release point.
With S the total proper area of a section, put

    y = √(S/S₀) = r/r₀,     m = M/r₀³,
    y″ = K y − m/y²,        y(0) = 1,     y′(0) = 0.

This is stronger than assuming only that the shell is instantaneously
in vacuum. Retain the mixed response of mass and curvature. A calculation
linearized in both around zero would discard it.

## How to keep the common term in a difference

At release a = y″ = K−m and y⁽⁴⁾ = (K+2m)a. For z = yᵖ the chain rule gives

    z″ = p a,     z⁽⁴⁾ = p a [ (3p−2)K + (5−3p)m ].

Thus p = 5/3 is the unique nonconstant power that eliminates m in
the ratio for arbitrary masses. For **z = (S/S₀)^(5/6)** we have

    z⁽⁴⁾(0) = Λ z″(0),       Δz⁽⁴⁾(0) = Λ Δz″(0).

The [Lean calculation](Contrast.lean) verifies these polynomial
implications, uniqueness and the two-radius alternative for a general
power. The [derivative test](test_contrast.py) differentiates the
equation independently. One moving release suffices. For two releases
on the same vacuum branch one may subtract even when both enclose
matter. Division requires a nonzero denominator. More generally, a
fixed linear combination, gain or additive constant on the transformed
readouts preserves the identity. A zero second derivative and a
nonzero fourth derivative falsify it without division.

For an observer clock marked in seconds the derivative ratio gives
c²Λ. A separate proper-time calibration matters even when the rates agree
at release. Substitution of t + b t³/6 for the proper-time argument
changes the ratio by 4b. If the second derivative vanishes, the fourth
derivative for these even releases just scales by the fourth power of
the nonzero initial clock rate. No smooth regular clock change can
rescue the failed zero test below.

### Resolution of a difference

Let D be the transformed difference or one absolute reading. At h
and 2h measure dᵢ = D(ih)−D(0). Time reversal makes the odd derivatives
at zero vanish. With a bound B on the sixth derivative throughout
the interval and error ε per D, use

    â = (16d₁−d₂)/(6h²),   e₂ = B h⁴/90 + 16ε/(3h²),
    f̂ = 2(d₂−4d₁)/h⁴,      e₄ = B h²/6 + 16ε/h⁴.

These error bounds follow from Taylor's integral remainder. For
0 ≤ u ≤ h the kernel (2h−u)⁵ dominates 32(h−u)⁵, so both remainder
differences have fixed kernel sign. If |â| > e₂ the ratio error
is at most (e₄+|f̂/â| e₂)/(|â|−e₂). Clock errors are additional.
For a fixed nonzero second derivative d₂/(4d₁)−1 starts at Λh²/4.
The [proposed value](../../static_cap/README.md) gives about 2.41 × 10⁻³⁶
for one second. A finite detector cannot infer that coefficient from
the sign of a change alone.

## Exact alternative with two later readings

Use positive radius until the last observation and K ≥ 0. At force
balance K = m the shell stays fixed and cannot give the strength.
Require both later readings on the same side of the initial radius. Otherwise reject the moving branch. For motion let s be the sign of motion, w = |y−1|, a = |K−m| and
θ = K/a. Integration from rest gives

    (w′)² = 2w [a + K w(3+s w)/2] / (1+s w),
    T(w) √a = I(w,θ) = ∫₀ʷ √[(1+s x)/(2x)] / √[1+θ x(3+s x)/2] dx.

Hence w grows strictly. For 0 < w₁ < w₂, I(w₂,θ)/I(w₁,θ) decreases
strictly with θ. Indeed the ratio of the integrands for any larger
θ to those for the smaller one decreases strictly with x, since
x(3+s x) increases throughout the interval. Its average on the
added interval is smaller than on the initial interval. Equate the
integral ratio to the measured T₂/T₁. At most one θ works. Then

    a = [I(w₁,θ)/T₁]²,     Λ = 3θa,     m = (θ−s)a.

Reject a missing root or a mass outside the declared branch. Use a
third area as a check. The controls recover Λ = 3/16 for inward
and outward motion and Λ = 0 for an inward zero-Λ control
by evolving the geodesic and inverting the two readings independently.
They check the third time and the factor of four from doubling the
clock unit. This is an inversion of measured times, not a choice of
Λ to match an external target. The measured premise is still required.

### A lower limit that does not depend on the value of Λ

For K ≥ 0 and m ≥ 0, at h and 2h the change ratio R = [z(2h)−1]/[z(h)−1] must satisfy

    R ≥ 192/(5π²) > 3.89.

For outward motion the acceleration is nondecreasing for nonnegative
m and K, so the radius change grows by at least four and the convex
power preserves that inequality. For inward motion the time ratio at
θ = 0 is the largest possible. Up to a common factor the corresponding
time is F(y) = arccos √y + √[y(1−y)]. Write g = √(1−y^(5/3)).
The slope dF/dg grows from 2/√(5/3) as y decreases. Its square is
36/25 times [1+(1+u⁴)/(u+u²+u³)] with u = y^(1/3). The derivative
of the bracket has numerator u⁶+2u⁵+3u⁴−3u²−2u−1 ≤ 0.
Thus 2/√(5/3) ≤ F/g ≤ π/2 by convexity and the endpoint values.
Combining 2 ≤ F(y₂)/F(y₁) with these bounds gives the stated limit.
It also applies to a putative radius readout since its inward change
ratio is at least that of the power. It need not hold for a difference
of two moving shells.

## Two tests on Level 202

The [receipt](record.json) records both manifest hashes for release
`20261203-electric-seams-v1` and the port and input hashes. Both
experiments are commissioned follow-ups on the registered wiring.

**Material guide.** At the [second release](../../../row_26/released_probe_ranges/README.md#what-the-stations-read-without-the-source-word),
stations 1597149570 and 1597149571 count upper singles. Write their
mean marks as p₂ and p₃. The two reference preparations place the
source's neutral member at 1597149967 or 1597149964. Test the centroid
R = (2p₂+3p₃)/(p₂+p₃) as an areal radius, with R₀ = 5/2. In the
held-source comparisons we get the following values of (R/R₀)^(5/3),
rounded to eight decimals. The calculation propagates the 10⁻¹²
allowance per recorded pattern.

| Booked action | Home | Contact |
|---|---:|---:|
| 1/8 | 1.00000000 | 0.99978918 |
| 1/2 | 1.00000000 | 0.99258982 |

These are booked actions. No proper duration is assigned to them.
Using the exact generator for both held and released sources, p₂−p₃
and its second derivative start at zero. Odd derivatives vanish for
the real launches. The fourth derivative is zero at home and 581/8
at contact. Since p₂+p₃ starts at one and R/R₀ = 1−(p₂−p₃)/[5(p₂+p₃)],
the powered reading has zero second derivative but **−581/24** as its
fourth derivative at contact. The zero test fails for every finite Λ.
The same obstruction holds for any smooth local calibration of the
imbalance with nonzero slope. This does not preclude a different
observable with an independently established area interpretation.

**Electric returns.** Observer 0 (1597151118) compares the [signed
responses](../../normal_plane/gram/README.md) of loops 1, 2 and 5.
Let Yₜ be the return matrices, using the same linear combination v
at launch and readout. Centre the free response at rest with C₀ = Y₀,
C₁ = (Y₀+Y₁)/2 and C₂ = (Y₁+Y₂)/2. The two-shear recurrence with zero
initial magnetic difference has Y₋₁ = Y₀ and is symmetric about the
half step. This averaging convention gives an even sequence. It does
not prove physical rest.

Let A = Y₀−Y₁ and B = Y₁−Y₂. The observed ratio for any nonzero v
is 2 + (vᵀ B v)/(vᵀ A v). The leading minors in the receipt prove
A > 0 and 8A/5−B > 0 even with error 10⁻⁵ per raw entry. The spectral
error bounds are 6 and 3(26/5) times that allowance respectively.
Thus the change ratio is **below 3.6** for the whole family. This
excludes an affine conversion to one shell's radius or powered reading
on equally spaced proper times for K ≥ 0 and m ≥ 0. A fixed gain and offset cancel.
Other clock spacings and a calibrated nonlinear area comparison require
their own test.

Both failures concern proposed instruments. Neither is a measurement of
Λ. The shortest positive test here needs one genuine round release on
the vacuum branch, a qualified clock and the two area ratios with
errors small enough to bound the inferred strength. The OPH [finite
gravity implication](../../../../../../../Lean/Geometry/SourceOrderEinsteinComposition.lean#L225-L250)
requires source and geometry on that same construction.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/dynamic_trace/contrast
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.dynamic_trace.contrast.read | diff - "$d/record.json"
python3 -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Contrast.lean")
~~~
