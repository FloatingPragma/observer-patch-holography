# Does the shape move when the six observers wait?

**Changing the preparation and waiting are different comparisons.** An entropy change can accompany a deformation along several directions at once. On one preparation the resulting signal recurs. On another, the area change even reverses sign after two further visits.

[Interactive shape](shape.html) · [Records](shape_clock.json) · [Calculation](shape_clock.py) · [Independent word replay](test_shape_clock.py) · [Entropy and volume](dual_face.md)

## 2a · Compare the preparation settings

Use the [same six holders](six_radii.md) 288, 291, 290, 481, 483, 480 on Level 4 of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the shared terminal comparison, unmarked launches, parked lowers and continuing records including waits. Take the chosen face 012. The [dual measurement](dual_meter.md) gives a shape matrix proportional to G⁻¹. At the reference G=gI, g=8/17. With n=(1,1,1)/√3, the prepared comparison gives

    g G⁻¹ = h² nnᵀ + h⁻¹(I−nnᵀ).

The lengths are the square roots of the eigenvalues. In the direction joining the centres of 012 and 345, the multiplier is h. In each of the two perpendicular directions it is 1/√h. Their product is one, exactly. **We arranged this by our choice of preparation.** In the [unrestricted volume comparison](dual_face.md#first-dial--let-the-volume-change) both volume readings change.

| Quantity | Ratio to reference | At h=128/127 |
|---|---|---:|
| Height along the selected axis | h | +.78740% |
| Each transverse width | 1/√h | −.39139% |
| Each of the two opposite selected faces | 1/h | −.78125% |
| Each of the other six faces | √((8h + h⁻²)/9) | +.26314% |
| Enclosed volume | 1 | 0% |
| Area of the whole surface | (1/h + √(8h + h⁻²))/4 | +.00205% |

At h=1 the derivative of each selected face is −1 in reference units and that of every other face is +1/3. The sum 2(−1)+6(1/3) vanishes. This is a first-order cancellation. The small positive change of the total area at finite h is real in these comparisons.

## Now let the contacts act

Launch at each h before A on 12 and 34. B serves 01, 23 and 45. Use fresh copies for each stop and include all launches. No earlier colour measurements are performed. Differentiate the prepared mixtures at h=1, then evolve that difference with the registered turns. The common electric phase cancels. The length response matrix at a stop is −G′/(2g) there, since the unperturbed reference is steady. Its trace is the fractional volume derivative. Subtract the derivative along the initial normal to obtain the selected face area derivative. The test checks all nine stops on the 90 words independently.

| Further records | Volume derivative | Along the selected axis | Selected area derivative |
|---:|---:|---:|---:|
| 0 | 0 | 1 | −1 |
| 1 | 3/8 | 1 | −5/8 |
| 2 | 15/32 | 11/24 | 1/96 |
| 3 | −9/128 | 11/24 | −203/384 |

These are changes **between nearby launches at the same age**, in relative units per h. They are not accelerations. The [sweep-steady control](steady_dual.md) shows that the shape response can also persist without a changing volume. The [four labelled comparisons](face_score.md) recover a conserved guide score. The choice of a monitored score and the choice of a proper spatial metric remain independent hypotheses.

## 2b · What would make it gravity?

A tide can stretch one direction and compress two. In a static spherical vacuum the radial and transverse relative accelerations have the ratio 2 to −1 to −1 and an amplitude proportional to mass divided by radius cubed. The local volume acceleration of an initially comoving, shear-free, infinitesimal cloud can therefore vanish at first order even with a gravitating source outside the cloud. [Schwarzschild curvature and tides](https://cosmo.nyu.edu/yacine/teaching/GR_2018/lectures/lecture23.pdf)

The three *preparation derivatives* above have that ratio too. A volume-preserving linear deformation in flat space gives the exact same data. The axes need independently calibrated distances tied to a common probe history before a change on an observer clock can imply geodesic deviation. The [scalar field proposal](field_shape.md) tests distance independently. A [localized matter test](relative_weight.md) could instead use one or two proper balls enclosing the source. No mass follows from the ratio of the three shape changes alone.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.shape_clock"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_shape_clock"
~~~
