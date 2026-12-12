# One timed return can distinguish equal spheres

[Two surveys of three neighbours](gram/README.md) can determine the vacuum trace without a horizon survey. The Level 202 electric increments fail a third survey in every fixed positive detector metric.

At a momentarily stationary round sphere, observer A sends a signal to a
freely falling reflector B. A measures the duration until the reply.
Given the initial proper radius R and angular separation θ, one prompt
return can establish Λ = 3/R² on the branch below. With neither a
radius survey nor a known angle, five disjoint returns of the same kind
can instead fix Λ from A's clock. The seven [Level 202 tags](../comoving_echo/README.md)
do not resolve this distinction. Two exact Einstein vacua with the same
reference area and angle fit all fourteen timestamp boxes.

## Conditions and one return

Suppose the reconstructed four-dimensional vacuum obeys Ric = Λg in
the [same stress convention](../vacuum_source/README.md). Require a
totally geodesic timelike tube with induced metric
−dt² + r(t)² dΩ², r positive and smooth. Here t is A's proper time
in light-distance units. Such a tube occurs at a spatial reflection
plane with round orbits. Its vanishing second fundamental form is an
independent physical hypothesis. A and B follow fixed angular labels.
Light follows the direct great-circle route in this tube both ways,
with zero turnaround delay. For send and return stamps s and b,

    ∫[s,b] dt/r(t) = 2θ.

The scalar Gauss equation on the tube gives 4Λ − 2Λ = 2Λ. Computing
the scalar of its metric gives 4r″/r + 2(1+r′²)/r². Thus

    2rr″ + 1 + r′² = Λr²,
    C = r(1+r′²) − Λr³/3 is constant,
    r″ = Λr/3 − C/(2r²).

The second line follows by differentiation. In particular no
assumption of constant spacetime curvature entered these equations.

Launch at s = 0 with r(0) = R, r′(0) = 0. Put w = R cosh(t/R).
For W = r′w − rw′,

    W′ = w (Λ−3/R²)(2r³+R³)/(6r²).

Since W(0) = 0 and (r/w)′ = W/w², the sign of r/w − 1 at every
positive time is exactly the sign of Λ−3/R². Integrate the two
reciprocals. Consequently

    sign[atan(sinh(b/R)) − 2θ] = sign[Λ − 3/R²].

Equality proves the target. For 0 < 2θ < π/2, de Sitter gives
b/R = asinh(tan(2θ)). The product dS₂(R) × S²(R) gives b/R = 2θ
and Λ = 1/R². The former tube is a spatial equator of global de Sitter,
the latter the product of a timelike geodesic and the sphere. Both
have vanishing second fundamental form and the same initial area.

## Five returns remove the initial survey

With unknown θ and no chosen launch epoch, take five disjoint positive
duration intervals on the same A–B comparison. Suppose for some h > 0
and centre u the five integrals of 1/w over them coincide, where
w = cosh(h(t−u))/h. This is a test using just timestamps. For an
interval of midpoint m and half-duration x the integral equals
2 atan(sinh(hx)/cosh(h(m−u))).

Each integral of 1/r is also equal by the physical path hypothesis.
Thus each interval has the same weighted mean of r/w with positive
weight 1/r. Continuity supplies five ordered equal values of r/w.
Rolle's theorem gives four zeros of W and then three of W′. At each,

    2(Λ−3h²)r³ = 3C.

A nonconstant solution takes any one radius at most twice. Indeed,
for Λ ≤ 0 the first integral forces C > 0 and r″ < 0. For Λ > 0
and C ≤ 0 the acceleration is positive. Otherwise the acceleration
is strictly increasing in r. At a turn with positive acceleration
the radius increases in both time directions away from that turn,
so that acceleration stays positive. The reversed assertion holds
at a turn with negative acceleration. A turn with zero acceleration
is the constant solution by uniqueness. Constant r itself gives
W′ = −rh²w < 0, impossible here. Therefore at least two of the three
radii differ, forcing **Λ = 3h² and C = 0**.
[Lean](Trace.lean) checks the scalar elimination. The geometric
constraint, calculus and mapping from observations are given above.
This is an exact implication. Approximate equality needs error bounds.

## What would an ideal repeat of the same clock test?

**Three disjoint prompt returns of exactly equal duration force a constant radius on this branch.** The three integrals of 1/r agree. Divide each by its duration. The mean value theorem supplies three ordered instants with the same r. The previous turning argument forces r constant, so the constraint gives Λ = 1/r². Two returns alone cannot decide it. In the expanding and contracting round control, intervals reflected across the waist have equal duration and equal integrals.

The [clock preparation](../beacon_observation/measure.py#L53-L55) applies one or two pulses per productive commitment. [Replaying the two click panels](compare.py) from those exposure words reproduces the recorded counts. All seven service comparisons at each of the three gateways span exactly two commitments of observer 0. Dividing the ideal phase difference by the duty gives (5−√5)π/6 radians each time. Hence even removing the sampling error completely from this hand would recover equal exposures. If these were equal proper durations of direct light echoes on the tube, the consequence would be the constant-radius relation. The exposure belongs to a productive service detector. Treating it as a calibrated light path is the very premise in question.

## Two histories within the measured uncertainty

[Replay](compare.py) uses the released radius-3000 follow-up, observer
0's double-pulse clock, gateway zero and the [simultaneous independent-axis
99% boxes](../sky_radar/angular/README.md). It checks the raw file digest,
prints the two addresses and manifest hash, and reconstructs the phases.
The archive records acknowledgments on productive services. Free fall,
prompt null propagation, the tube and a proper clock remain hypotheses.

The earlier [comoving bound](../sky_radar/angular/README.md) uses the expanding flat slicing with scale factor exp(ht). The fixed angles here refer to a closed slicing with a minimum radius. The two reflector prescriptions differ.

As a retrospective resolution control take R = 250 reference radians
and θ = 0.7235/R in **both** geometries. Centre the de Sitter waist at
26 reference radians. At each recorded midpoint m the product
half-duration is 0.7235. The de Sitter half-duration is
R asinh(tan(θ) cosh((m−26)/R)). Keeping each midpoint fixed, the
required individual timestamp shifts stay below 0.00069 and 0.00168
respectively, inside 0.0028385 for all seven pairs. The first pair's
two predicted half-durations differ by more than 0.002. These test
values demonstrate ambiguity in the time boxes. They are neither a
rate estimate nor a physical size assigned to Level 202. A qualified
waist launch resolving the one-return sign would break the ambiguity.

Run from the repository root with mpmath and NumPy installed.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/normal_plane
python3 -B "$d/compare.py"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Trace.lean")
~~~
