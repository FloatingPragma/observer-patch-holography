# How much can an uncertain field aperture explain?

**On this small registered chart every positive spherical kernel of the tested form misses at least one of the four entropy slopes by 8.68% or more.** This is a calibration test for a proposed energy measurement. Gravity concerns the [shared spacetime reading](../GRAVITY.md). No area, geodesic or curvature was measured here.

[Input comparisons](cap_mix.md) · [Calculation](aperture.py) · [Numbers](aperture.json) · [Independent checks](test_aperture.py) · [Smooth source control](smooth_cap.md)

Keep the [same four field registers](cap_mix.md), same centred flux, hidden +3 write and same stops. The receivers group the faces around face 40 by the three-mode angular construction. Each line gives the complete interval over which exactly the listed number and identities of faces remain. We include both endpoints to favour the proposed interpretation. The slope s is in nats per unit increase of the probability of a write at zero.

| Faces | Selected angle | Allowed angular interval, radians | s |
|---:|---:|---:|---:|
| 3 | .175 | .156459–.200072 | .215177 |
| 5 | .225 | .207214–.256868 | .267382 |
| 8 | .300 | .278275–.308438 | .282991 |
| 12 | .350 | .340403–.350048 | .309557 |

Use the [positive cap kernel](shell.md), allowing any radial profile and common positive gain K. At the nominal angles with K = 2π × 4.241219631, the successive shell estimates are .083838, .046238 and .052930. A positive source would give an increasing or constant sequence. The full transverse price is .080422. No compactness premise is needed for the following stronger test.

Write r = tan(a/2) and u = 1−cos θ for each source direction θ. Then

    s(a)/r = K ∫ max(1 − u/(1−cos a), 0) dE.

Each integrand is nondecreasing. Even allowing independent errors of 10⁻⁷ in both angles and slopes, the smallest possible first ratio exceeds 2.1438, while the largest last ratio is below 1.802. This numerical allowance tests calculation stability. It does not bound the systematic error of a finite chart.

For a common absolute error e, necessarily (sᵢ−e)/rᵢ,max ≤ (sⱼ+e)/rⱼ,min for i < j. Take the largest lower bound over pairs. For relative errors substitute (1−e)sᵢ and (1+e)sⱼ. At the nominal apertures the minima are .042454 nats per unit probability and 16.70% respectively. Allowing the whole intervals gives infima .021712 and 8.6856%. They use separate optimizations. A point response s = H r with the recorded adjusted angles attains the absolute limit on the closed intervals. The relative limit follows by balancing the largest lower and smallest upper ratio in the same way. An independent linear program checks the exact nominal optimum with arbitrary positive weights on rings.

A signed source, a different definition of local energy, or a different angular reconstruction need separate tests. The result cannot exclude gravity or assign a mass to a defect. It establishes a minimum error for using this field comparison as one input to the gravitational calculation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.aperture"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_aperture"
~~~
