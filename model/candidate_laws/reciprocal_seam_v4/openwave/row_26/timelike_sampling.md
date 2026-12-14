# How many launch directions separate the two controls?

**One direction distinguishes the two synthetic controls. Four common directions at each speed suffice to separate their volume bounds.** The [volume calculation](timelike_volume.md) uses continuous angular means. Here the input consists of individual chord times and swept angles from [Cartesian propagation](test_timelike_rays.py). The [finite test](test_timelike_sampling.py) bounds the omitted directions analytically. No v4 probe or spherical survey is identified.

## 2a · Raw settings and one distinguishing comparison

Use rim radius and ordinary null speed one. At the same rim stations compare the two crossings at each launch angle α from inward radial, with initial speeds 1 and 1/√2. Keep elapsed rim time T and unwrapped central arrival angle Φ, correcting clocks and endpoint delays as in the continuous survey. Use the following squared launch sines a=sin²α and weights.

| a | Weight |
|---:|---:|
| .062665750637 | .228543803422 |
| .301051987582 | .378791018594 |
| .623775485547 | .294144398146 |
| .894859717411 | .098520779838 |

At the third setting alone, slow (T,Φ) changes from (1.734876, 1.320645) to (1.289470, .879772). Either comparison separates these two predictions at absolute error .22 per reading at exact launch. This test cannot infer the volume of an unknown profile.

## 2b · Finite angular bounds

Write ⟨·⟩ for the weighted sum above. For each speed estimate

    M̂ = (2/3) ⟨T/√(1−a)⟩,
    Ĵ = 4/3 + ⟨√(a/(1−a)) [Φ−2 acos √a]⟩.

Subtracting the flat angle integrates its known endpoint behaviour exactly. Replacing the weights by the probability density (3/2)√(1−a) da gives the exact means M,J. For light the two expressions are exact at nominal settings on both controls.

For the slower chords let z=x², h=2−N², Y=zh, g=dY/dz. In these controls N=1+λz(1−z) with λ=0 or .4. Substituting Y=a+(1−a)t² in the turning integrals gives

    T = 2√(1−a)/u ∫₀¹ p(Y) dt,         p(Y)=1/g,
    Φ = 2 acos √a + 2√(a(1−a)) ∫₀¹ d(Y) dt,     d(Y)=−h′(z)/(h g).

For λ=.4 the test gives rational polynomials of degrees seven and six approximating p and d uniformly to .009 and .020. It verifies both inequalities after clearing denominators by subdividing in z until all Bernstein coefficients are positive. Here h≥.79 and g>.68. At λ=0 use the constants 1 and 0.

The polynomial parts in the mean integrands have degree at most seven in a, including the factor a for the angle. The rounded weights reproduce the first eight monomials to 2×10⁻¹² each. Substitution into Yʲ preserves nonnegative coefficients summing to one. Each approximant has absolute coefficient sum below 600, giving less than 10⁻⁸ error after scaling. The two positive averages each incur the uniform residual. Thus sampling costs at most

    |M̂ₜ−Mₜ| ≤ 4/(3u) · 2 · .009 + 10⁻⁸ < .034,
    |Ĵₜ−Jₜ| ≤ 2 · (2/5 + ⟨a⟩) · .020 + 10⁻⁸ < .03201.

**One sufficient precision budget.** Allow .0001 radian launch error and .003 absolute error per time or angle, including numerical propagation and instrument errors. The rational checks give |dp/dY|<2 and |dd/dY|<5. Using |p|≤1/.68, |d|≤.88/(.79·.68) and ∫|∂Y/∂α|dt≤2/3 in the regularized formulas bounds both raw slopes by 9. Thus each raw change is below .004. The sums of the absolute time and angle weights are each below .99. Evaluate the estimators using nominal angles.

Allow .004 twice, for displacement of the observations from nominal and again for their inference errors. With sampling included, the four mean half-widths are .008, .008, .042 and .04001. Taking all corners in the [volume envelope](timelike_volume.py) gives these outward bounds.

| λ | Nominal slow estimates M̂ₜ, Ĵₜ | Shape B including errors |
|---|---|---|
| 0 | 1.885618, 1.333333 | .937 to 1.137 |
| .4 | 1.747712, 1.062100 | 1.147 to 1.363 |

The angular approximation error has a rational certificate. The raw trajectories are numerical, with their error included in the stated requirement. These four directions come from a sufficient rule. No minimum for volume inference is asserted. Another geometry needs independent bounds between angles, including for the light paths. The slow probe must follow the same metric as the light and the clocks.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_timelike_sampling" "$m.test_timelike_rays"
~~~
