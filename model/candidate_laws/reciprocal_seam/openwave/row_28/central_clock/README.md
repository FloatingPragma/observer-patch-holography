# A central clock from two pulses and two cuts

**Two pulse shapes can measure a vacuum rate without a radius survey**
on the conformal clock branch below. This uses the entropy response
of each cut at the electric midpoint and one clock interval later.
Pulse energy, width, both aperture sizes and fixed gains cancel.

On the regular period-384 chart the two pairs of pulses give distinct
positive *apparent* rates. The light bearings on the same chart require
zero on a common de Sitter interpretation. These records cannot set
the absolute vacuum scale that way.

[Exact ratios](record.json) · [Replay](read.py) · [Finite elimination in Lean](Clock.lean)
· [Tests](test_clock.py) · [Pulse work](../../row_26/vacuum_release/retarded/cold/region/disk/NOTE.md)
· [Six transmissions](../../row_27/phase_source/stationary/direct/triangle/NOTE.md)

## What would suffice

Use light distance as time. Suppose a geodesic central clock has two
nested symmetric windows of proper half-durations a and b. Assume
the same compact translated preparations are contained in both.
For pulse j, let Sⱼ(L,t) be the entropy derivative at zero launch
probability in the window of half-duration L, averaged over opposite
time offsets ±t. With a time-symmetric preparation only one offset
is needed. At each nonzero preparation probability use a mixture of
equal opposite displacements with the launch label withheld.
Conditioning on the label gives no entropy response.

Use the [central magnetic line](../../row_26/vacuum_release/retarded/cold/source/diamond/NOTE.md#which-clock-makes-the-undriven-line-stationary)
and its [linear modular response](../../row_26/vacuum_release/retarded/cold/source/diamond/line/NOTE.md#entropy-of-the-interval).
For the curved branch suppose those comparisons pull back from the
vacuum line in conformal time x = −exp(−Ht)/H with the same primary
weight, including the smearing Jacobian. Here H > 0 is a rate to
determine. The flat limit uses x = t up to translation. In flat-slicing
de Sitter, x is conformal time on the geodesic at the origin, from
dx/dt = exp(−Ht), and Λ = 3H². Identifying the measured clock and
response with that geodesic and this conformal law is a physical
hypothesis. A thermal spectrum alone cannot make this identification.

On x₋ < x < x₊, the interval clock is log[(x−x₋)/(x₊−x)]. Take
x₊ = x(L), x₋ = x(−L). Its reciprocal derivative in proper time is

    ξ_L(t) = [cosh(HL)−cosh(Ht)]/[H sinh(HL)].

The modular generator acts linearly in ξ and its derivative. In
particular on a test f of the magnetic line the infinitesimal change
is ξ′f/2−ξf′. The response of a fixed displacement is a linear
functional of this generator by the first law. Translating the pulse
is equivalent to translating ξ in the opposite coordinate convention.
Averaging the two offsets replaces cosh(Ht) in the generator by
cosh(Ht) cosh(H·offset). Thus for constants Eⱼ and Bⱼ independent
of the window, allowing an unknown fixed gain per pulse and cut,

    Sⱼ(L,t) ∝ [Eⱼ cosh(HL) − Bⱼ cosh(Ht)]/[H sinh(HL)].

This step assumes a geometric modular action on the same compact
pulse in each window. The [paper's disk result](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2276-L2323)
establishes the flat radial correspondence in its wave limit. Its
finite calibrations concern energy. They give no automatic curved
modular action or exact finite identification of disks with intervals.

## Eliminate the unmeasured quantities

At offsets 0 and T compute r = S(0)/[S(0)−S(T)] separately in each
pulse and cut. Denote the two values at a by x,y and those at b by u,v.
Writing q = cosh(HT)−1, we have 1+qr = (Eⱼ/Bⱼ) cosh(HL). Consequently

    u = kx+d,    v = ky+d,    k = cosh(Hb)/cosh(Ha),    k−1 = qd.
    q = (v−u−y+x)/(uy−vx),       ΛT² = 3 acosh²(1+q).

All divisions require nonzero denominators. A single pair of readings
at one cut leaves both the pulse coefficient and the rate unknown.
For the flat branch the paper gives r = (L²−Jⱼ/Eⱼ)/T² when the
moment is in clock units. Then k = 1, d = (b²−a²)/T², and the same
elimination gives q = 0. A further offset on either cut has to obey
[S(0)−S(2T)]/[S(0)−S(T)] = 4+2q if its translated support still fits.
The [controls](test_clock.py) recover HT = log 2 on two different
window pairs and the flat value under unequal moments and gains.

## Same releases, two independent comparisons

The fixed [OW-26 slopes](../../row_26/vacuum_release/retarded/cold/region/disk/readings.json)
and [OW-27 triangle](../../row_27/phase_source/stationary/direct/triangle/readings.json)
use identical regular periodic c2–c5 comparisons with material exchanges
off. These are commissioned simulations. Match the four disk profiles
at (0,0) by radius, exponent and electric work. At each width take
the two exponents m = 3,4. The angular receivers A, B, C at
(96,0), (120,0), (96,24) compare opposite pilot signs. A separate
placement verifies cancellation even when the source overlaps a pilot.
This is a retrospective reanalysis. The receipt includes the hashes
of both input records. No Level 202 sky or clock is supplied by them.

| Pulse width | Cuts | Apparent HT | Interval allowing 10⁻⁷ per slope | Predicted angle if centroid times the ray |
|---:|---|---:|---:|---:|
| 9 | 16, 20 | 0.013963 | 0.01391–0.01402 | 54.65°–54.73° |
| 15 | 16, 20 | 0.014824 | 0.01480–0.01484 | 54.06°–54.09° |

The positive values disagree even allowing unknown half-durations.
With width 9, replacing cut 16 by 10 gives HT ≈ 0.007995. On the
period-192 regulator this last pair gives q < 0. The receiver
calibration matters. Each r is monotone separately in its two inputs
on these boxes. The numerator and denominator of q are multiaffine
in the four ratios. Positivity of the denominator at all vertices
makes q a weighted average of its vertex values. Rational bounds on
q therefore cover the full error boxes. The displayed rates and
angles are numerical conversions. This sensitivity test supplies no
finite-shot error estimate.

**Optical prediction.** In the static de Sitter patch with
f = 1−H²r², define dσ = dr/f. Then the optical metric is
dσ² + [sinh(Hσ)/H]² dΩ². A simple direct geodesic triangle there
lies in a hyperbolic plane. Its angle sum is π minus H² times its
optical area. All three [observed corners](../../row_27/phase_source/stationary/direct/triangle/NOTE.md#bearings-and-times-on-the-same-record)
are exactly 60° by the integer and rotation checks. Identifying those
bearings with the ray angles of any nondegenerate such triangle
forces H = 0, independently of all synchronizations and distances.
If the common centroid of 59.829 comparisons also measures each
side d in central clock units, the equilateral cosine law gives
cos α = cosh(Hd)/(1+cosh(Hd)), yielding the last column.

The flat calibration is consistent with the smooth plane formula
and the three bearings. The finite slopes do not share that exact
calibration. An observed central HT on the qualified branch would
fix the strength in inverse squared clock units. Conversion to metres
requires a proper duration. Transferring the comparison to the
[physical Level 202 observers](../static_cap/README.md) remains open.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.central_clock
d=model/candidate_laws/reciprocal_seam/openwave/row_28/central_clock
python3 -B -m "$m.read"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Clock.lean")
~~~
