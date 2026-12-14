# What if the two electric links subtend the same solid angle?

**The observed electric phases then predict a quantitative conflict with the proposed radial geometry, even with a regular centre.** The conflict uses an extra assumption about the probe and a sign throughout the source. Different solid angles can reproduce both the flat and the perturbed readings.

[Checks](test_radial_link.py) · [Idle-link readings](idle_link.json) · [Apparatus](idle_link.md) · [Shell hypotheses](../row_27/equal_shells.md#2b--from-the-regional-responses-to-the-ray)

## 2a · Which comparison is measured?

At 290 compare the outer 291–290 and inner 290–481 increments across the ninth visit. On the calibrated near-zero branches, φₒ/3 and φᵢ/5 both give 1/108 rad for the reference and for ψ. Their ratio has exactly zero slope under admixture. The [electric comparison](idle_link.md) proves this on the released six holders.

Opening the contact to the sixth holder changes the five-holder experiment. At count nine, 291 or 290 reports a vacancy with probability .400483 on the reference and .387348 on ψ. This event was impossible with only the five colour holders enrolled. Thus even the charge records differ from the unprobed ones by **at least .387 in total variation**. The change itself depends on preparation. No undisturbed geometric response follows just by treating this probe as weak.

## 2b · A bound independent of the shape of the core

Use the same static, fixed areal stations x = 0,1,2, linearization and symbols as [the original test](idle_link.md#2b--a-test-of-one-proposed-spatial-calibration). Grant that the two measured coefficients track the **unprobed** source response with one common gain, including the duration, and no independent varying phases. Use a fixed solid angle Ω on each link. Its section is ΩL²x². In each comparison assume the two electric alternatives share the same normalized radial flux profile, so their difference of squared fields factors. On the inner link let the fraction enclosed be f(x), fixed in areal coordinates, with 0 ≤ f ≤ 1 and finite

    W = ∫₀¹ f(x)² dx/x².

The outer flux fraction is one. For electric energy proportional to flux squared per section times proper length, the two weights at flat reference are W/Ωᵢ and (1/2)/Ωₒ. At equal angles the measured equality forces **W=1/2**. No point charge at zero is used. A filled core with f=min(1,(5x/4)³) realizes this normalization.

Write δ for the slope toward ψ, in units of κ for the geometric functions. Assume the [pressure moment](../row_27/clock_null.md) correspondence throughout and extend the incremental radial null sign m′+x²p ≥ 0 to the interior. The equal-shell result gives m(1)=16, p=0 on [1,2] and energy moment E₁=4. From P₂−P₁=0 and P₁=0 one obtains ∫₀¹ x²p dx = ∫₀¹ x⁴p dx = 0. Thus a regular centre gives

    dμ(y) = (m′(y)+y²p(y)) dy/16
    ∫₀¹ dμ = 1,     ∫₀¹ y² dμ = (16−2E₁)/16 = 1/2.

The fractional electric response density is D=h+n, where h=m/x and n′=m/x²+xp. Hence D=16 on [1,2], and D′(y)dy = 16 dμ(y)/y inside. Subtract the weighted inner mean of D from 16 and exchange the integrals. With d=1/(1+W),

    δ log[(φₒ/3)/(φᵢ/5)] / (16κ)
        = ∫₀¹ [∫₀ʸ f(x)² dx/x²] dμ(y)/(Wy)
        ≥ ∫₀¹ (y−d)₊ dμ(y)/[(1−d)y²]
        ≥ (1/2−d²)/(1−d²).

Indeed the unused tail weighs at most 1/y−1. The last integrand dominates (y²−d²)/(1−d²) since y²(y+d) ≤ 1+d. At d=2/3 the required slope is **at least 1.6κ**. Even using the .000236 rad reference errors gives W>.493 and a slope above 1.49κ. This is an error on the reference calibration. Finite phase precision alone does not fix a derivative. The test also integrates the filled core with the [regular interior](../row_27/test_equal_shells.py) scaled to 16, obtaining 6.84662κ.

## What the stations still need

The bound is positive whenever W>√2−1. With the exact common gain this requires Ωᵢ/Ωₒ>2(√2−1). An independent aperture comparison, or one continuous unbranched cone with no change of solid angle at 290, would suffice for this step. Sharing a [single face](word_ranges.md) gives no such survey. The [directional geometry test](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5067-L5073) assumes measured areas per solid angle.

For a control fix Ωᵢ/Ωₒ=2/9 and take a finite conducting electrode at d=.9. Set f=0 below d, one above. Then W=1/9 and the two reference coefficients agree. Take p=0, m(0)=0 and m′ proportional to x¹⁰(1−x²/b²)² up to b=√(17/22), zero beyond, normalized to m(1)=16. This regular distribution has mean squared radius 1/2 and reproduces E=(4,28,68). Since b<d, D=16 wherever either electric link contributes. The ratio stays fixed to first order.

The aperture and flux profiles concern an independent test field. Their identification with the material source or a varying charge distribution would need another calibration. Neither control supplies that identification, the change of proper volume, or an absolute gravitational coupling.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_radial_link" "$m.test_idle_link"
~~~
