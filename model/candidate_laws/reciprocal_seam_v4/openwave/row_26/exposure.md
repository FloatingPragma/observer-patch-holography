# Does uniform exposure recover the conserved source?

**The spatial end bond matters.** Even knowing the entire distribution of the instantaneous uniform cost and separately the joint colour register of both terminal holders leaves a conserved difference of .1565625 unresolved. Including the active end **bond** gives an exact formula with a bounded time-boundary term.

[Checks](test_exposure.py) · [Local conservation and readings](source_transport.md) · [Stationary rates](live_source.json) · [Shared trial](shared_relays.md)

## What is paid at a visit

Use the same simulated Level 4 colour path 291–290–481–483–480 and fixed exterior as [source transport](source_transport.md#2a--a-terminal-comparison). Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. All holders count continuing records, including waits. At time t name the holders from the active end, starting at 291 before A and 480 before B. Let o and i be the present outer and inner odd probabilities. A common change of both active contact durations gives a relative action derivative D=(π/2)(o+i) radians. Including the electric waits adds a constant here.

Use the five positive local scores q in this same order, with q₀=2o. The [one-visit continuity law](source_transport.md#1-and-2a--what-flows) including the change of order gives

    q_next = (q₃−i, q₄+i, q₁+i−o, q₂+o−i, q₀).
    R = 2q₀−q₁+q₃−2q₄,
    Q = 4(o+i) + 5o + R_next − R.

Thus the coefficient of the outer term is nine and the inner four in sign units. Since |R|≤2Q, replacing Q by the mean of 9o+4i over n visits costs at most 4Q/n. The endpoint difference cancels over a stationary sweep. The checks also verify each step on the two moving launches and the unread mark from their branch and repeat probabilities.

## Why the extra term is necessary

Use the [stationary trial](live_source.md) with odd probabilities x,y on the outer and inner active bonds at either origin. Holders 290 and 483 can infer these from their repeats r using p=3−4r at A. The reference gives x=y≈.223876, the uniform trial x=y=4/13 and the second harmonic gives x≈.178689, y≈.237705. These three points are affinely independent. Their signed triangle determinant exceeds .0047 even at .00001 error per repeat. Therefore 4 and 5 are forced in any fixed affine rule using o+i and o up to a bounded total time difference. Uniform alone would give 13(x+y)/2 from the first two settings. It overestimates Q on the third by 5(y−x)/2, about .14754.

**A matched pair that also defeats nonlinear conversion.** In the same binary colour plane remove the common electric phase from the sweep F=BA. Use the two supplied stationary preparations

    Y = −93 I − 233 Re F + 474 Re F² + 80 Re F³ + 96 Re F⁴,
    ρ± = (I ± Y/1000)/32.

Re takes the Hermitian part. Use the same common rotation average as in the [shared reference](overlap_reference.md). These are chosen controls. The coefficient norm bound 976 ensures positivity. The [exact dyadic check](test_exposure.py) takes traces on the 32 words before the common rotation. At either origin Y has zero trace and zero partial trace on retaining just 291 and 480 together. Its traces against outer odd, inner odd and both odd are −501, +501, 0. Rotation averaging preserves these claims.

So the probabilities of 0, 1, 2 active odd answers are exactly **9/16, 6/16, 1/16** on both trials at every count. A joint measurement of the two disjoint signs on fresh copies reads this histogram. In contrast, 290's outer repeat at the first A is .6914140625 on plus and .6835859375 on minus. The Q difference, minus less plus, is 501/3200. The test checks it independently by summing the five local operators. The exclusion covers corrections based on the separate endpoint marginal and uniform histogram, plus any bounded total difference over time. It leaves open their joint correlations, spatially resolved signs and disturbed histories.

## What this supplies for G2

On the [local entropy combination](source_transport.md#which-entropy-has-this-source) the two variations from the common reference have identical uniform cost changes yet differ in entropy slope by (2s/7)(501/3200) ≈ .024606 nats. The same obstruction holds for differences of arbitrarily small mixtures with that reference. This is a calibration test before any fixed-volume restriction. Identifying that entropy combination with a regional reading and the weighted contacts with normalized stress would need independent evidence. A volume condition can restrict the directions. The result establishes no universal conversion to physical energy or proper time.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_exposure"
~~~
