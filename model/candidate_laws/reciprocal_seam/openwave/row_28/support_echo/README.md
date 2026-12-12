# Two echoes after release distinguish support from vacuum curvature

A station held at fixed nonzero areal radius releases a reflector **at
rest beside it**, marking zero on its own proper clock. Two subsequent
launch and return pairs can identify both the support acceleration
and the vacuum curvature on the stated static branch. The reflector
needs no clock. A third echo tests the answer.

The [release age test](../release_age/README.md) applies the necessary timing inequalities to all seven passive echoes, allowing an arbitrary unobserved release time. It constrains that hypothetical history without claiming the release took place.

In an exact **synthetic control**, times in units T of (3,4) and (5,9)
give **0.131568697 < HΛ T < 0.131568700**. A uniformly accelerating
station in flat space can reproduce the first pair exactly. It gets the
second reply at 8.683065 instead of 9. Both alternatives allow an
accelerated observer. What changes is the inferred vacuum curvature.

[Choice of controls](DESIGN.md) · [Rational enclosures](controls.json) ·
[Finite algebra](Release.lean) · [Independent trajectories](test_check.py)

## What one observer would compare

Assume a pure round static de Sitter region of radius R and a stationary,
nonrotating station at areal radius r. Let s = r/R with 0 < s < 1,
q = √(1−s²), HΛ = c/R and K = HΛ/q. Proper support acceleration is
cKs, from the proper radial gradient of log q times c². Require recoil-free
release on a radial timelike geodesic and identified prompt reflections
on the same freely moving target. Require direct null propagation with
calibrated turnaround and clock delays. Record the launch and return
times a,b from release, 0 < a < b. No external time origin enters.

In units of R, embed the radial de Sitter section as
−X₀²+X₁²+X₂² = 1. A point of static coordinates (θ,ρ) is

    (sech ρ sinh θ, tanh ρ, sech ρ cosh θ).

This gives the radial metric sech²ρ (−dθ²+dρ²). The station has
ρ₀ = artanh s and θ = Kτ for its proper clock τ. At release the mirror
has the same event and normalized velocity. Its trajectory parametrized
by its own proper duration in units R/c is

    (sinh u, s cosh u, q cosh u).

Its second derivative is the position vector normal to the hyperboloid,
so it falls freely. Its fixed ratio X₁/X₂ = s/q implies
sinh ρ = sinh ρ₀ cosh θ. Direct outgoing and incoming null segments give
θ = K(a+b)/2 and ρ−ρ₀ = K(b−a)/2 at reflection. Substitution gives

    sinh(K(b−a)/2) = 2s sinh(Ka/2) sinh(Kb/2)
    s = 1/(exp(Ka)−1) − 1/(exp(Kb)−1).

Conversely a positive finite pair satisfying the equation puts the
reflected event on this orbit. For a new launch t the finite reply is

    b = log(1 + 1/(1/(exp(Kt)−1) − s))/K

when the inner denominator is positive. A nonpositive denominator
predicts no finite return.

**Flat control.** In units c=1 take a station of constant proper
acceleration K following (sinh(Kτ),cosh(Kτ))/K and an inertial reflector
at X=1/K. At release they coincide and have equal velocity. At reflection
the two null legs give exp(Ka)−1 = 1−exp(−Kb), exactly the same
equation with s=1. The flat station moves away from the reflector.

## Why two pairs suffice

Take 0 < a₁ < b₁ < a₂ < b₂. For each pair the right side of the
equation for s equals K/4 times the integral of csch²(Kt/2) over that
interval. The ratio of the early integral to the late one increases
strictly with K. Indeed the log derivative of the integrand with
respect to K is −t coth(Kt/2), strictly decreasing in t since
sinh v cosh v > v for v > 0. Its weighted mean on the earlier interval
is therefore greater. As K tends to zero the ratio tends to

    (1/a₁−1/b₁)/(1/a₂−1/b₂).

It tends to infinity as K grows, by the separated launch times.
A unique positive K with equal differences exists precisely when
that limiting ratio at zero is below one. Recover s from either pair.
Check s ≤ 1 independently. Values above one fail both branches. The
coincident free case s=0 supplies no delayed echoes. A single pair
admits both the flat choice and a continuum of positive curvatures,
since its difference decreases continuously from infinity to zero
(differentiate and use that v/sinh² v decreases).

## Exact timing test and falsifier

Set x = exp(KT) > 1. For (3,4) and (5,9), equating the two values of s
and clearing positive denominators gives

    x³(x−1)³(x²+x+1)(x⁵+x⁴−1)(x⁵−x−1) = 0.

Only x⁵ = x+1 is possible. This polynomial increases strictly above
one and crosses zero between 1 and 2. The first pair fixes
s = 1/[(x²+x+1)(x−x⁻³)]. [Lean](Release.lean) verifies the cleared
echo algebra, factor implication and uniqueness. The geometric proof
and general integral comparison above are informal.

[Exact rational calculations](check.py) bracket the roots for this
schedule and for s=1 on the first pair. They enclose logarithms using
twice the odd atanh series through degree 63 in z=(x−1)/(x+1), bounding
the remaining terms by 2z⁶⁵/(1−z²). All displayed bounds are checked
outward, including the square comparison for HΛ T = q log x.

| Control | K T | s | Held reply for launch 1 | Reply for launch 5 |
| --- | ---: | ---: | ---: | ---: |
| Static vacuum | 0.154697 | 0.525985 | 1.088785 | 9 |
| Flat, matched to (3,4) | 0.082765 | 1 | 1.090294 | 8.683065 |

Holding back the earlier launch gives a separate consistency check.
With exact inputs, a held time error at most 0.0005 T separates these
predictions. Changing just the second pair to (5,8) fails even the
zero-limit ratio gate since 1/12 > 3/40. The independent tests intersect
the two trajectories with the light paths. With noisy inputs the full
admissible times must be propagated, including error in the release
event. The rational enclosure widths are calculation errors only.

## Which premise remains on Level 202?

The [seven archived comparisons](../comoving_echo/README.md) use an
existing neighbour and productive acknowledgment. They establish
neither an initial coincident free release nor a supported stationary
observer with direct prompt paths. Assigning the first home record
of observer 0 as the release would insert a new event. No measured
rate or exclusion on those comparisons follows from the example.

For this route, the additional preparation is a witnessed, initially
comoving release beside a supported observer. Two identified echoes
and an independent conversion of its clock units T to proper seconds
then give HΛ on the qualified branch. Compare 4πc²/HΛ² with the
[fixed area A₂₀₂](../static_cap/README.md) on the same reconstruction,
or equivalently compare Λ = 3HΛ²/c² with 12π/A₂₀₂. Clock, branch,
pixel and propagation calibration remain explicit. Choosing T to
obtain agreement would forfeit the test.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/support_echo
python3 -B "$d/check.py" --verify
python3 -B "$d/test_check.py"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Release.lean")
~~~
