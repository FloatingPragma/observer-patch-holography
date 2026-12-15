# Four count comparisons for a changing ball

**A second proper clock is dispensable at first order about a flat rest ball, if observers can count calibrated events throughout it.** Count markers in a thin shell and in the interior. In each sample also count the mean number in a small local causal diamond. These four changes determine the change in boundary area at fixed proper volume when the mean relative drift of marker density agrees between shell and interior. A change of density in flat spacetime can copy the entire signal if this condition fails.

[Calculation](ball_survey.py) · [Numbers](ball_survey.json) · [Checks](test_ball_survey.py) · [Static comparison](diamond_capacity.md) · [First curvature](first_curvature.md)

## 2b · What C and D would compare

C marks one event on its own clock. For each event nearby let u be the last time on C from which light can reach it, and v the first time a reply can get back. Use T=(v+u)/2 and r=(v−u)/2. D must be able to identify the same tips and intervening events where the two compare records. This needs a complete light-cone order or calibrated prompt signals. A delay in forwarding can change both labels.

Use a smooth four-dimensional neighbourhood with no missing sectors, caustics or alternate paths. Set c=1, and let C be inertial with proper ticks in the flat reference. Pick a ball at T=0, r≤R. Repeat the same survey for both signs of a differentiable preparation change. Allow the geometry to depend on direction and time. The following readings denote **logarithmic derivatives** at the reference.

* Cₛ and Cᵥ use the counts in a thin shell at R and in the whole ball, in a short T window. The shell has a fixed radar thickness.
* Bₛ and Bᵥ use the corresponding **mean local counts per sample**. At sampled locations take two events on a tracked probe separated by ΔT=h, centred at the observation. Ask for the number of markers causally between the two. The probes must be at rest in the reference frame at the sampling event. Smooth first-order drift is allowed. No probe has to report its own elapsed proper time.

Take the narrow-window and small-h limits with a controlled refinement of the population, or bound the finite errors. Require independent coverage of both samples in the reference area and volume measures. An unbiased probe sample with matched repeat trials suffices. Sampling at a counted marker itself can bias the count and needs its own correction. Quantities below use the expected counts or calibrated quadratures. Relative rates and derivatives must be resolved on that population.

## Why the four changes suffice

Both null gradients of T±r have zero norm. Hence the gradients of T and r are orthogonal with opposite squared norms. Write those norms as −1/N² and +1/N². If dA is proper area on the intersections of the two level sets, coarea gives

    dV₄ = N² dA dr dT,        dV₃ on T constant = N dA dr.

These identities use normal lengths and allow angular motion of the coordinate lines. N=1 in the reference. A moving probe has dτ/dT=N times the usual inverse Lorentz factor relative to the slice normal. Its velocity vanishes at the reference, so motion drops out to first order. For smooth scalar marker intensity m per proper four-volume, the leading local count is m π(dτ/dT)⁴ h⁴/24 by the [flat diamond normalization](../../../../../Lean/Geometry/FlatDiamondNormalization.lean). Applying the leading term to derivatives requires a uniform derivative remainder bound. In particular, fitting one interval cannot establish it.

Assume uniform positive reference intensity. Let a,v be the log area and proper volume derivatives on the radar region. Let nₛ,nᵥ and dₛ,dᵥ average δlog N and δlog m over the reference rim and ball respectively. The local count is constant across the reference at leading order, so a first-order change of normalized sampling weights drops out. The four equations are

    Cₛ = a + 2nₛ + dₛ,        Cᵥ = v + nᵥ + dᵥ,
    Bₛ =     4nₛ + dₛ,        Bᵥ =     4nᵥ + dᵥ.

Thus

    F = Cₛ − (2/3) Cᵥ − Bₛ/2 + Bᵥ/6
      = δA|V / A + (dₛ−dᵥ)/2.

Indeed an outward shape displacement f of a round reference sphere adds ∫f dA to δV and (2/R)∫f dA to δA. A first-order tilt of the flat rest slice contributes zero since its extrinsic curvature vanishes. As 2V/(RA)=2/3, a−2v/3 gives the relative area derivative after adjusting the radius to hold volume fixed. This permits the surveyed boundary to deform. It does not convert an entropy change at a moving boundary into the required [fixed-volume entropy change](../GRAVITY_PLAN.md). Use the same corrected region and boundary convention for that comparison.

If all four slope errors, including geometric remainders, are at most ε and |dₛ−dᵥ|≤b, the error is at most 7ε/3+b/2. A common unknown drift cancels. For a calibrated positive ηA and an independent entropy slope s with error e, the stationarity residual s + ηA F then has error at most e + ηA(7ε/3+b/2). A gain error must be propagated separately. The measurement cannot by itself establish stationarity on untested variations.

All four readings are necessary **within this linear design** even at fixed density. The first four columns in the equations above are invertible and the target uses every row. To realize independent changes already in spherical geometry, use

    ds² = (1+t n)²(−dT²+dr²) + r² (1+t g)² dΩ².

Choose n and g independently in the span of (r/R)² and (r/R)⁴. Their rim and volume means can be set independently since the rim values are both one and the volume means are 3/5 and 3/7. The area derivative is twice the rim g, and the volume derivative is the mean of n+2g.

## A transient signal and an indistinguishable flat alternative

These are supplied controls. Set R=1. In Cartesian coordinates with r=|X| and z the third component, put

    φ(T,X)=(1+T)r²+(3z²−r²)/2,       Ω=1−tφ.

In a bounded neighbourhood for sufficiently small t, take the metric Ω² times Minkowski with constant marker density. Direct light rays and central times agree with the reference. On T=0 the mean φ is 1 on the sphere and 3/5 inside. The true a is −2 and v is −9/5, giving **−4/5** at fixed volume. Ignoring the two local calibrations gives −12/5 even in the thin-shell limit.

Integrate the marked four-volume response −4φ directly, using a shell of half-width 1/64 and local probes at fixed positions. The receipt uses the time-centred value. Symmetric averaging over T gives the same derivatives because the response is affine in T.

| Local span h | Mean local shell slope | Mean local interior slope | Recovered F |
|---:|---:|---:|---:|
| 1/4 | −4.026628 | −2.425000 | −.792480 |
| 1/8 | −4.007878 | −2.406250 | −.798730 |

The independent check integrates each local displacement square to h²/30 in the normalized reference diamond. Odd terms cancel, so the mean φ gains h²/10. The finite answer is exactly −4/5 − 2(⟨r²⟩shell−1) + 2h²/15. This error formula is specific to the control.

Now keep the metric flat and multiply the marker intensity by Ω⁴. Both descriptions have the same causal order, central times and marker measure for every t. For example, use the very same sampled event coordinates in the two models. Every count is identical. True fixed-volume area response in the second model is zero. Its entire F comes from the density contrast. A separately calibrated interior clock or a source proof constraining the density change could break this ambiguity.

## What the archive actually supplies

The [two verified Level 202 prefixes](diamond_capacity.md) supply only a central check here. For observer 0, applying the flat local formula (24 count/(πh⁴))^(1/4) to the complete consultation intervals centred at count 1200 gives .48016, .28853 and .14574 at spans 16, 128 and 2048. They cannot all give a constant reference factor exactly on these scales. Those counts belong to the shared primary. The records do not identify a population filling the effective ball, its density response, or the pulse and probe histories for the [two-packet variation](sky_pair.md). This is a conditional area reconstruction, with no area coefficient or gravity reading extracted from v4.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.ball_survey"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_ball_survey"
~~~
