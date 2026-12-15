# What tests the trace of the source?

**Four signed preparations give independent trace gradients for one family of alternative actions. All four vanish for the conformal action.** Their field profiles on unit de Sitter agree exactly across those actions. Consequently this test shows what would extend the [beam argument](beam_response.md) to every symmetric stress, without claiming the physical choice of action.

[Readings](trace_gradients.json) · [Calculation](trace_gradients.py) · [Checks](test_trace_gradients.py) · [Pressure discriminator](coupling_choice.md)

## 2a · Which profiles do the observers resolve?

Use the [five-write calibration and short guides](harmonic_stress.md) of Level 202 group 4077605815. The receipt checks the manifest and pins the calibration. Pair 24 supplies the field-0 gain A, with A★=.5138000163 at O=(m=1/2,r=0). Holders 10…13 on separate 24-holder colour guides report the X and Y signs at lags zero through four. One sweep takes two continuing writes on each path. The guide signs fix the response to the following supplied linear drives.

For each original chart direction n=+x,−x,+y,+z set T=m−1/2 and

    a=T+n·r,     b=T−n·r,     ψ±=(a±b²)/2.

Both solve the flat wave equation. Use each as a separate displacement at equal squared amplitude, randomizing the overall sign without a label. Subtract the two slopes, keeping every trial. On sky direction ν use z=T−ν·r, c=ν·n and primitive

    [(1−3c) z²/2 ± (1+3c+5(3c²−1)/2)(z³/3−z/(3N²))]/2.

Use the same plateau, smooth extension and angular weights as the calibration. The measured lag-one contact gives the centred difference at step 1/N. Its cubic correction and degree-four angular moments yield ψ± exactly on the sampled grid. The symmetric stencil of step 1/32 resolves their first and second derivatives at O. Freezing the turns gives zero.

## 2b · Which stress would follow?

Use signature −+++ and the supplied metric g=A⁻²η. As in the [action comparison](coupling_choice.md), add −λ(Scal−12)Φ²/2 to the conformal matter Lagrangian, with Φ=Aψ. Here λ denotes the extra coupling. Every member has the same field equation at Scal=12. Its stress differs from conformal stress by

    λ [3g U + g □g U − ∇∇U],      U=δ⟨Φ²⟩=A²ab².

This contribution is conserved because the divergence of the Hessian differs from the gradient of the wave operator by Ric acting on dU, with Ric=3g. The common vacuum subtraction removes any state-independent trace. The conformal stress contrast has zero trace. The full signed stress at O vanishes for every λ since Φ vanishes with equal gradients on both arms and U vanishes through second order. Thus no connection term enters its first covariant derivative there.

The trace τ changes by λ(12U+3□gU). Since da and db are null with flat product −2, □η(ab²)=−8b. Hence the coordinate gradient at O is

    dτ = −24 λ A★⁴ db.

Both N=160 and 320 give the coefficient −1.67258307 per λ. The absolute determinant of the four rows db=(1,−n) is 2. Their least singular value is √[(5−√17)/2]. At λ=−1/6, the minimally coupled action with mass squared 2, the measured profiles imply a trace-gradient matrix with least singular value .18458444. The tests independently differentiate the minimal kinetic stress. Both the inferred central stress and divergence are below 10⁻¹² in absolute numerical residual for each basis contribution. At λ=0 the trace gradients vanish to that precision.

The rank conclusion at λ=−1/6 survives errors below .046 per matrix entry, since operator error is at most four times that bound. This threshold assumes the common central zero and calibration. It gives no precision for choosing λ from the signs. Nonzero central residuals need bounds on response gradients as well.

## Why four suffice

Assume a smooth pointwise linear response E=δ(G+Λg) to this same conserved stress, with the [beam experiment's hypotheses](beam_response.md). Its trace-free result leaves, at O,

    E = κ δT + B τ

for a symmetric B. Taking the divergence costs no derivatives of the response coefficients here because the input vanishes at O. The linearized Bianchi identity on the vacuum and source conservation require B to annihilate each raised trace gradient. Four independent gradients force B=0. With fewer than four independent gradients a nonzero covector orthogonal to them gives an invisible B by its tensor square. Lorentz equivariance would already restrict B to a multiple of g.

This implication needs a nonzero λ **if these are the tests**. If λ=0, these fields probe only the trace-free sector. Independent pressure measurements or a second physical curvature could separate the actions. The experiment supplies neither a traceful material identification on v4 nor a local response law, absolute coupling, or area change.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.trace_gradients"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_trace_gradients"
~~~
