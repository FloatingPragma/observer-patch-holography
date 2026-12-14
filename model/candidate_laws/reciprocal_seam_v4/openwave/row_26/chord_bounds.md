# What can a triangular light trip tell observers about area?

**One transverse timing can separate two shells with identical radial returns.** In the synthetic test below an angular separation of .004 radians works. Ten times smaller or larger fails to certify separation with these bounds. A separate clock comparison fixes the conversion to proper area.

[Calculation](chord_bounds.py) · [Rational enclosures](chord_bounds.json) · [Checks](test_chord_bounds.py) · [Level 4 experiment](chord_spokes.md) · [Level 3 experiment](../row_27/chord_loop.md)

## 2a · Readings and errors

O records two radial round trips to I and J and a loop O → I → J → O. Require static point stations, prompt redirection after removing known delays, reciprocal propagation and identified shortest paths. The two direct experiments above read the onset of a joint response to mirror settings. Interpreting that onset as this particular flight time still needs independent evidence.

Take unit light speed and the centre's own time. For optical radial distances a₁,a₂ and shortest crossing c the durations are

    R₁ = 2a₁,   R₂ = 2a₂,   T = a₁ + a₂ + c.

The desired crossing c₀ joins the same bearings at their mean optical radius ā. Moving both endpoints radially costs |a₁−a₂| in total, so |c−c₀| ≤ |a₁−a₂|. For measured values with tildes and absolute errors e₁,e₂,eT use

    ĉ = T̃ − (R̃₁ + R̃₂)/2
    |ĉ−c₀| ≤ e = eT + max(e₁,e₂) + |R̃₁−R̃₂|/2.

Indeed the return errors x,y contribute at most (|x+y|+|x−y|)/2 = max(|x|,|y|). This accounts for imperfect shell matching without assuming independent errors.

O measures the separation θ of the two bearings. Compare a stationary receiver's proper interval at ā with O's emission interval for two labelled pulses along the same repeatable route. Their ratio is the lapse N(ā) in the geometry below. Include clock calibration and any interpolation to the mean shell in its uncertainty.

## 2b · From the chord to an interval for the radius

Assume a static spherical domain, a regular centre and no shortcuts outside the domain. Normalize N(0)=1 and write

    ds² = N(a)² [−dt² + da² + ρ(a)² dΩ²].
    r = Nρ,   A = 4πr²,   dℓ = N da.

Supply an independent bound |ρ′| ≤ K throughout every radius the shortest crossing can visit. A collar of half-width c₀/2 suffices since radial travel out and back costs twice the excursion. At ρ₀ = ρ(ā), for 0 < θ ≤ π,

    2ρ₀ sin(min(Kθ,π)/2)/K ≤ c₀ ≤ ρ₀ θ.

The upper bound uses the arc along the shell. To prove the lower bound for K > 0 map each point to the plane in polar coordinates

    R = max(0, ρ₀/K − |a−ā|),
    φ = min(π, K × angular distance from I's bearing).

The radial speed is at most |da/dt|, the angular speed is at most K times the spherical speed and KR ≤ ρ(a). Thus the planar path cannot be longer than the optical path. Even a path through the centre maps continuously since R vanishes there. The planar distance between endpoints gives the stated bound. Flat space with ρ=a and K=1 attains it. A constant-radius collar gives the K=0 limit. [Lean](ChordRadius.lean) checks a separate, looser scalar estimate based on the maximum radial excursion.

For c₀ in [c₋,c₊], θ in [θ₋,θ₊] and N in [N₋,N₊] with positive lower angle and lapse, the code takes t=min(θ₋,3/K) or θ₋ for K=0. The cubic sine bound gives a rational enclosure

    N₋ c₋/θ₊ ≤ r ≤ N₊ c₊ / [t(1−(Kt)²/24)].

The leading fractional width for small θ and small errors is 2(e/ρ₀+δ)/θ + K²θ²/24 plus the fractional lapse width, with δ the angular half-error. A pilot radius therefore suggests θ ≈ [24(e/ρ₀+δ)/K²]^(1/3) for K > 0. Check the finite intervals at the chosen angle.

## Controls with known answers

Set ā=1, N=1, K=1 and both radial returns to 2. Allow absolute error ε=10⁻⁹ on each duration, θ in radians and N. The spatially flat case has ρ=a and c=2 sin(θ/2). On a round spatial three-sphere of curvature radius 100, ρ=100 sin(a/100) and the spherical distance formula gives c=200 asin(sin(.01) sin(θ/2)).

The [receipt](chord_bounds.json) encloses every inferred interval over the allowed noise. True equal returns give a worst excursion of 4ε for the inferred chord endpoints by the same sum and difference identity above. Angle and lapse endpoints can move by 2ε. Alternating sine bounds through orders five and seven, and z ≤ asin z ≤ z(1+z²) for 0 ≤ z ≤ 1/2, keep the arithmetic rational. The latter follows by bounding the integrand by its endpoint value. The receipt rounds interval endpoints outward in trillionths.

| θ (radians) | Flat radius interval | Round radius interval |
|---|---|---|
| .0004 | [.999984991408, 1.000015002076] | [.999968324908, .999998335413] |
| .004 | [.999997831334, 1.000001502001] | [.999981164770, .999984835810] |
| .04 | [.999933182670, 1.000000153334] | [.999916517198, .999983526742] |

**Clock control.** Keep ρ=a and choose N=1 or N=1+a²/100. Every radial and triangular time on O's clock agrees. At a=1 the two clock ratios give areal radii 1 and 101/100, radial proper distances 1 and 301/300 and areas divided by 4π of 1 and 10201/10000.

These are geometric controls. A [fixed-volume comparison](angular_area.md) still requires the interior integral 4π∫r²N da or an equivalent constraint, measured on the same source preparation. The controls supply no v4 bearing, slope, lapse or gravity calibration.

~~~sh
mod=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$mod.chord_bounds"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$mod.test_chord_bounds"
~~~
