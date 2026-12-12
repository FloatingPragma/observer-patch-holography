# Two released surfaces remove the gravity of the moving interior

[One shell followed past release](contrast/README.md) can suffice on a spherical vacuum annulus. The higher derivative of the powered area retains Λ even in a difference. The cancellation below applies to the second derivative taken alone.

**Two fractional accelerations and one initial area ratio determine Λ**
on the spherical branch below when the intervening matter and both rim
pressures vanish. The mass inside can be unknown and both releases
can accelerate inward. The clock scale matters. A common area gain
cancels. No horizon identification enters.

On the prepared Reciprocal Seam wave chart the two groups can bound
the unwanted **pulse contribution** to this comparison, including the
long tail of the phase generator. They do not yet report absolute
accelerations. Subtracting the blank from both accelerations would
eliminate the very term sought.

[Release algebra in Lean](Trace.lean) · [Replay](read.py) ·
[Receipt](record.json) · [Metric and control checks](test_trace.py) ·
[OW-26 dynamic release](../../row_26/vacuum_release/retarded/cold/region/disk/causal/shell/NOTE.md)

## The comparison

Let the two groups release negligible test clocks initially at rest on
two concentric round surfaces. At release compare proper areas with
one area conversion. Each group uses its own synchronized clocks and
records the square root of the ratio of its later area to its initial
area, called y. Use elapsed proper time in light-distance units. The
two initial areal radii are a and b, with b > a. Form

    q = (area_b / area_a)^(3/2),    x_a = y_a″(0),    x_b = y_b″(0),
    L = 3 (q x_b − x_a)/(q − 1).

For example, a proper-clock interval T and reports at T and 2T suffice
for a bounded approximation when the initial radial speed vanishes.
Use [8(y(T)−1) − (y(2T)−1)]/(2T²). If |y⁽⁴⁾| ≤ D and each normalized
reading has error at most ε, the error is at most DT²/2 + 9ε/(2T²),
by Taylor expansion and cancellation of the third derivative. Clock
errors must be included separately. For known q, acceleration errors
e_a,e_b give at most 3(e_a+q e_b)/(q−1) error in L. For an interval
of q strictly above one, evaluate all endpoints, since at fixed x the
derivative with respect to q has constant sign. A clock running twice
as fast in both groups divides the inferred L by four. The proper time
calibration must be independent of the predicted Λ.

## Exact result on a spherical domain

Use the common [Einstein equation and stress convention](../volume_readout/VACUUM.md)
G + Λg = 8πG_N T, in four dimensions with light speed one. Require a
smooth neighbourhood of the two releases and the intervening annulus
with areal coordinates and no radial shift,

    ds² = −N(t,r)² dt² + dr²/f(t,r) + r² dΩ²,      N,f > 0.

Match the two release events on one such orthogonal slice. This is
a restriction on the reconstructed clock and range comparisons. It
does not prescribe a shared update time. The annulus may evolve. In
the orthonormal frame at fixed radius call the energy density ρ and
the normal pressure p. The [independent Christoffel calculation](test_trace.py)
on arbitrary N and f gives

    8πG_N ρ + Λ = (1−f−r ∂ᵣf)/r²,
    8πG_N p − Λ = 2f ∂ᵣ log N/r − (1−f)/r².

For m = r(1−f−Λr²/3)/2, the first gives ∂ᵣm = 4πG_N r²ρ.
The initially resting geodesic has r″ = −Γʳ_tt/N² = −f ∂ᵣ log N.
The second equation thus reads

    r³ x_r = Λ r³/3 − m(t,r) − 4πG_N r³ p(t,r).

Subtract at the two radii. Write E for the intervening integral
of 4πr²ρ dr and B_r = 4πr³ p(t,r). E uses the areal coordinate
measure from the constraint, **not** the proper volume weighting
4πr²/√f. No condition on the inner mass, pressure or its time
derivative is needed. The result is

    Λ = L + 3 G_N (E + B_b − B_a)/(b³ − a³).

Only the correction needs a mass and length conversion. If the
annulus and rim terms vanish, the common ordinary-gravity contribution
cancels exactly. For example q = 27/8, m/a³ = 2, Λ = 3/16 gives
x_a = −31/16 and x_b = −229/432, returning Λ despite both inward signs.
One release alone leaves m and Λ confounded. A uniform additional
energy density ρ with p = −ρ shifts L by +8πG_N ρ. Hence a calibrated
stress reference is essential. A different radial matching slice in
a time-dependent experiment would need its own flux correction.

## A local control for stress at release

At one rim release two additional radial clocks with equal and opposite
local rapidities ±χ relative to the initially stationary one. For each,
use its own proper time to record the second derivative of areal radius
divided by the common starting radius. Denote these by x₊, x₋, x₀.
With nonzero χ the [metric check](test_trace.py) gives

    Z = [x₀ − (x₊ + x₋)/2]/sinh²χ = 4πG_N(ρ+p).

In the orthonormal time and radial frame the diagonal entries of the
Hessian of radius divided by radius are x₀ and (∂ᵣ f)/(2r). Opposite
velocities cancel the mixed entry, including any time derivative of f.
The two Einstein components above give the negative sum of the diagonal
entries as Z. If ρ,p are uniform across the annulus including both rims,
then L + Z = Λ − 8πG_N p. In particular this gives the effective
constant in the presence of pressureless matter and a uniform vacuum
term. One needs a separate correction for other pressure and evidence
for uniformity. These absolute release records are open.

## Without spherical symmetry at first order

Use the [released-area identity](../../row_26/vacuum_release/retarded/cold/region/disk/causal/shell/NOTE.md#from-a-moving-interior-to-a-released-shell)
for perturbations of a flat reference. Keep the absolute first-order
vacuum term, taking Λ and the material source to first order together.
The gravitational inputs are K = Λ + 8πG_N ρ and
P_nn = −Λ + 8πG_N p_nn. Consequently

    −8π r³ x_r = ∫ K dV + r ∮ P_nn dA
               = −8π Λ r³/3 + 8πG_N (∫ ρ dV + r ∮ p_nn dA).

Here x_r uses the acceleration of the released area radius, averaged
over the shell. The same formula for Λ follows with E the annular
energy on the reference slice and B_r = r ∮ p_nn dA. Interior pressure
and its evolving spatial moment have canceled in the dynamic identity.
The [metric test](test_trace.py) adds a static-patch vacuum variation
to the [anisotropic evolving source](../../row_26/vacuum_release/retarded/cold/region/disk/causal/shell/METRIC.md)
and recovers the added Λ. Nonlinear errors in this use of the formula
must be bounded independently. This is distinct from the exact
spherical result.

## What the two pulse groups can determine

Use the [local work and traction experiment](../../row_26/vacuum_release/retarded/cold/region/disk/causal/shell/stress/NOTE.md)
on the regular triangular c2 chart. The participants at each cut are
the face owners on the crossing seams. Owners between the cuts report
work. Their comparisons are the blank-subtracted symmetric quadratic
readings of the electric differences and fluxes on matched copies,
including the current on each oriented cut seam. Test the annulus sum
of work and both signed sums of midpoint dotted with traction. The
existing experiment specifies the phase calibration, opposite signs,
paired comparison counts, launch streams on the 61 central faces,
and the family of splits 0 ≤ α ≤ 1. This is a commissioned experiment
on periods 192 and 384. It uses no archived Level 202 data.

Let W be the conserved phase work. The existing
[uniform bounds](../../row_26/vacuum_release/retarded/cold/region/disk/causal/shell/stress/NOTE.md#bounds-without-sampling-the-space-of-launches)
hold at ages 0, 1 and 2 for every nonzero launch in that class. For
integer chart cut i set d = i−8 and t_d = 2(d!)²/[3(2d+1)!]. The
absolute work outside i is at most W t_(d+1)² and the absolute
traction moment at i is at most W [48(i+1/2)t_d²]. The annulus
needs just the first bound at its inner cut. Add the two traction
bounds and call the combined dimensionless bound e. For α = 0 the
unfiltered factor in each term makes all three contributions exactly
zero for cuts ≥ 9, by support. This does not require zero total work.

The following last column is **conditional**. Identify the chart radius
ratio with b/a, the work assigned between the cuts with E, and the
two moments with B_a,B_b, all in one energy conversion. The error in
L from this pulse in units G_N W/a³ is then at most 3e/(q−1).

| Period | Cut radii | e below | Pulse error in those units below |
|---|---|---:|---:|
| 192 | 12, 16 | 0.000672 | 0.001472 |
| 384 | 120, 128 | 2.464 × 10⁻¹³⁴ | 3.46 × 10⁻¹³³ |

The first pair reuses the [recorded measurements](../../row_26/vacuum_release/retarded/cold/region/disk/causal/shell/stress/readings.json).
The second tests the same class farther from the source before any
periodic image can intervene. The replay checks the available margin
to the boundary in axial coordinates. It repeats the asymmetric launch
on period 384 through two comparisons and tests all 1,662 and 1,770
crossing seams for the α = 0 reader. Moving a unit flux mark to (128,0)
with its opposite at (0,0) gives an outer moment above 16. The control
lies outside the launch class. The small bounds are rational tail
estimates, independent of floating point precision or sampled resolution.

## What remains to determine the strength

The [finite Einstein implication](../../../../../../Lean/Geometry/SourceOrderEinsteinComposition.lean#L225-L250)
requires a common physical source and reference. The field comparison
here bounds one excess on a two-dimensional chart. It has yet to be
identified with the three-dimensional annulus and its two surface
stresses. It supplies no bound on other stress, on the blank or on
support forces. A common nonzero interior contribution need never be
weighed for this test. If one compared **only differences** between
occupied and blank releases on the same geometry, their common Λ
would cancel [exactly in the algebra](Trace.lean).

For a comparison of **effective** constants, include any common
constant density ρ₀ with p₀ = −ρ₀ in Λ_eff = Λ + 8πG_N ρ₀.
Indeed E₀ = 4πρ₀(b³−a³)/3 and B₀,b − B₀,a = −3E₀. The formula for
Λ_eff then needs only deviations from this reference in the correction.
The split between a bare constant and that uniform contribution drops
out. Both the prediction and the readings must use this convention.
An absolute acceleration is essential even in this case.

To test the [supplied Level 202 prediction](../static_cap/README.md),
the same late observers need the absolute fractional releases, the
initial ratio, the independently calibrated proper clock and a bound
on the complete correction on that law, or finite implications to
those readings. An interval for Λ excluding the predicted value
would reject that identification on this branch. Neither a proper
area per screen cell nor an identification of the horizon is needed
for this route. No release reading or correction in SI units is
claimed here.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/dynamic_trace
python3 -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.dynamic_trace.read | diff - "$d/record.json"
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Trace.lean")
~~~
