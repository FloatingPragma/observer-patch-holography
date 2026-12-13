# A sender can determine Λ from flight times alone

The [five-launch test](../beam/README.md) excludes six bearing readers for the proposed direct ray identification, even with both radial axes unknown. No calibrated angular flights are inferred.

**Conditional finite implication.** On the [static spherical vacuum
annulus](README.md), one radial echo and **nine** distinct oblique
angles with direct retraced echoes suffice in exact arithmetic.
This is an upper bound. The emitter supplies a calibrated clock and
the local launch angles to the outward normal. The work, outer
clock, arrival angle, radii and interior mass can all be withheld.

Use the [same ray assumptions](OBLIQUE.md#what-the-observers-must-supply).
Each ray must reach the same stationary spherical surface and
retrace its path, with known turnaround removed and no grazing or
turning en route. No angular sweep in this note was measured in the
catalogue.

## What the emitter sees

Write T for half the radial return time, f = F(a), μ = 2M/a and
k = Λa²/3. For X = sin²α let L(X) be the oblique duration divided
by the radial duration. In the [clock-only calculation](OBLIQUE.md#can-the-charge-comparison-be-withheld)
set s₀ = a/(T√f), s = s₀(1 − a/r), l = s₀(1 − a/b). Then

    G(s) = [(1 − s/s₀)² − μ(1 − s/s₀)³ − k]/f,
    ∫₀ˡ ds/G = 1,          L(X) = ∫₀ˡ ds/[G √(1 − X G)].

Each measured X must obey X max G < 1. The duration is strictly
increasing in X. Equal exact delays can describe two azimuths at
one polar angle. An oblique return cannot have the exact radial
duration.

G begins at 1 and ends at an **unknown** D > 0. Its only possible
interior extremum is a maximum, requiring positive mass. Let ℓ(v)
be the length with G ≥ v. By [the positive determinant
argument](OBLIQUE.md#what-finitely-many-rays-distinguish), it
suffices to bound the number of sign changes of ℓ₁ − ℓ₂ for any
two candidate profiles, allowing unequal total lengths and unequal D.

## At most eight changes of sign

Below the lesser maximum, split the level axis at 1 and the two
values of D. A profile has three possible forms, in order.

1. Below both endpoint levels its width equals the full length.
2. Between its endpoint levels its width is the distance from the
   higher end to a single crossing. The inverse level as a function
   of width is a polynomial of degree at most three.
3. Above both endpoints the width is the distance between two
   crossings on either side of a peak. Use the [peak formula](OBLIQUE.md#counting-possible-sign-changes)
   with the reciprocal magnitude of the quadratic coefficient about
   the peak in place of h.

The first interval has two constants. Their difference has the
same sign as the difference of the length atoms in the determinant
argument, if nonzero.

Between successive distinct endpoint levels there are at most two
intervals. On each, constant versus varying gives at most one
crossing. Two single crossings give at most three by polynomial
identity unless their inverse functions agree throughout.

For a peak versus a single crossing, the latter segment must have
D > 1 since its higher endpoint exceeds both endpoint levels of the
peak segment, one of which is 1. Thus it must have positive mass.
Its inverse measured inward from the right has negative cubic
coefficient. The peak inverse has **positive** third derivative at
every positive width. Indeed every Taylor coefficient of g′(u)
after the constant in the peak formula is negative. The successive
coefficient ratios of (1 − 3u) raised to −1/2 are below 3 and the
multiplier is 1 − 4u. Hence the inverse level is constant minus a
quadratic plus strictly positive even terms from degree four on.
Rolle's theorem gives at most three intersections.

Above all endpoints two peaks give at most two intersections unless
identical, by the same peak calculation. All these bounds include
interval endpoints by continuity and Rolle's theorem on the interior.
Each sign change uses a distinct zero of a nonidentical piece. A
change across exact agreement can use the adjacent nonidentical
piece's endpoint. At unequal maxima the final one-sided tail has
the sign present at the lesser maximum. At equal maxima both widths
then vanish. There are at most 3 + 3 + 2 = **eight** changes.
The kernel argument therefore forces identical width functions
when nine distinct oblique timing ratios agree.

## Recovering the units and orientation

Equal widths give equal total lengths and equal minimum levels.
If the minimum is below 1 it equals D. Inverting between D and 1
determines both polynomials from their common left end. If both
D values exceed 1, the interval between 1 and the smaller D
determines both polynomials from the common right end. Exactly
one D equal to 1 with the other larger would require a peak and
a single crossing to agree above 1, impossible by the opposite
third derivatives. With both D equal to 1, use the tied-endpoint
argument of the [clock-only calculation](OBLIQUE.md#can-the-charge-comparison-be-withheld).

Recover the unique extrapolated minimum s₀ beyond the interval.
At that point A = G″(s₀)/2 = T²/a². Thus

    Λ T² = −3 G(s₀)/s₀²,          Wₐ T/γ = l A.

The second reading is an independent prediction given the charge
calibration. This proves uniqueness. Existence, finite timing errors,
physical units, the vacuum identification and the stress reference
must be established on the proposed application.

## One shorter test between two examples

For the [equal-clock examples](README.md#even-if-the-clocks-agree)
the limiting launch angles are 90° and about 16.44°. At 30° the
flat example reaches the outer shell. The other ray turns short
of it. Require a **tag from the outer plate** to distinguish a
genuine arrival from an unassisted return. A blank tests the
detector and a radial control checks the relay. This discrimination
only applies to the two specified alternatives.

The [two-contact comparison](../echo/direction/README.md) resolves
two electric responses on the charged copy. It supplies no calibrated
angle or retraced path. Whole-count timing could hide a short delay.

[Timing controls](flight.json) · [Forward calculation](flight.py) · [Independent tests](test_flight.py)

At a held 15° launch the predicted ratios are 1.00359086 and
1.44985056. With a two-count radial duration these give 2.0072
and 2.8997 counts. They round differently on a nearest-count
instrument with known launch phase. A common first-arrival rule
that rounds up would put both at three. The relay tag at 30° avoids
this distinction if the direction, detector and direct range are
qualified.

Run from the research root with NumPy, SciPy and pytest.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.local
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/local
python3 -B -m "$m.flight" | diff - "$d/flight.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
~~~
