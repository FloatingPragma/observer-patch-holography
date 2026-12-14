# Can a better ruler reconcile the two regional stress readings?

**No common radius ratio removes a discrepancy of at least .0001083 nats in one regional response.** A single independently calibrated direction could establish which comparison must fail, with the geometric conditions below. Both may fail.

[Source readings](nested_stress.md) · [Exact bounds](scale_conflict.json) · [Calculation](scale_conflict.py) · [Controls](test_scale_conflict.py)

## 2a · Cost before choosing a radius

Use the [Level 4 release](shared_relays.md) on 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated readings on the same supplied reference. Compare the two repeat frequencies at 290 and 483 with the delayed returns at 481. For the 1% changes toward uniform and toward the second harmonic, respectively, the [nested calculation](nested_stress.json) gives the middle and whole modular derivatives times the step in nats,

    (m,w) = (.0009221005, .0055131517)
    (p,q) = (.0000593854, .0014368645).

Take the same reference event, centre 481, rest direction and two fixed proper volumes across the perturbations. The exact leading [G2 comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253-L283) would multiply the inner response by k = λ⁴, where λ = ℓ₅/ℓ₃ and ℓ is the volume-equivalent radius. The stress itself may differ between perturbations.

Allow E=.0000100001 and H=.0000700001 on the inner and outer readings, including deposit rounding and the stated 10⁻⁶ frequency uncertainty with calibration fixed. Let e bound an additional absolute departure in each of the four responses. Then

    e ≥ max(k(m−E)−w−H, q−H−k(p+E)) / (1+k).

The first quotient strictly increases, the second strictly decreases. They meet at k=(w+q)/(m+p)=7.0811167, giving e>.0001083. This is sharp for independent error intervals. Increase the first outer and second inner readings and decrease the other two by their full allowances including e. The two ratios then coincide. Shared measurement errors may restrict these choices further. The discrepancy could come from finite-region corrections, stress variation, or a wrong physical identification. It does not exclude the shrinking-region theorem.

## 2b · One terminal record on the reference

Without additional departures the first pair requires 1.55 < λ < 1.58 and the second 2.10 < λ < 2.36. Suppose the two boundaries and their observer correspondence have been verified independently. Grant transparent static spherical optics as in the [chord survey](chord_survey.md), with increasing optical radius r/N, regular centre and no trapping. Write x=r/R₅ for areal radius in outer rim units and a=R₃/R₅. Require the following spatial bounds on U=dℓ_proper/dr,

    U nondecreasing,    U(x)√(1−x²) nonincreasing.

These hold on an increasing-radius ball of constant nonnegative curvature, including flat space. They need separate justification on a new geometry.

Station 291 on the outer rim sends one identified ray with inward sine in [.615,.625]. Require an independent bound .995 ≤ g=N₅/N₃ ≤ 1.005. Equip the inner rim with an absorbing array and both rims with receivers. A hit or a positive outer return must be confirmed. Losing the ray is inconclusive. The conserved angular momentum per unit frequency gives sine b/(ag) at the inner rim for launch sine b.

* **Inner hit.** Then a ≥ b/g > .61. The volume calculation below gives λ < 2.092. The second harmonic needs an additional error above .0000018 nats in at least one response.
* **Outer return.** The ray turned before reaching the inner rim. Thus a ≤ b/g < .63 and λ > 1/.63. The uniform comparison needs an additional error above .000028 nats.

Indeed λ³ is the integral of x²U on [0,1] divided by its integral on [0,a]. Increasing U shifts weight outwards compared with flat space. Relative to the hemisphere density x²/√(1−x²) the multiplier is decreasing and shifts weight inwards. Comparing the averages on either side of a and using convexity of (1−v)⁻¹ᐟ² in the inner hemisphere integral gives

    1/a³ ≤ λ³ ≤ (3π/4)√(1−3a²/5)/a³.

The exact check uses π < 22/7. Each terminal cost follows from the corresponding one-sided quotient above. The [paired tags](live_lapse.md) supply no independent physical placement, optical receiver or absolute g.

**Failure control.** With N=1 and a=.64 both U=1 and U=1+10x¹⁶ give an inner hit. The first gives λ=1.5625. The second violates the upper shape condition and gives λ≈2.142. A single terminal record cannot distinguish these geometries.

## Replacing the spatial bounds

With nontrapping static spherical geometry, let M and J be the [chord time and bearing averages](chord_survey.md), and L the cube root of the corresponding time-weighted mean of N³ relative to each rim. Then

    λ = (M₅/M₃)(J₃/J₅)^(2/3)(L₅/L₃).

Use common proper units for both clocks. Errors within 3% on each M and J and 1% on each L give a ratio uncertainty factor at most (1.03/.97)^(5/3)(1.01/.99) < 1.128. A threshold of 1.82 separates the two required ranges. In a flat reference with uniform lapse, two prompt radial returns to 481 from the two rims on its own clock suffice at 6% relative timing error each. The scheduled colour appointments measure different quantities. Neither optical test has been performed on these preparations, and neither supplies the action stress, an absolute mass or an exterior force.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.scale_conflict"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_scale_conflict"
~~~
