# A signed entropy change on four nested caps

**The same four cap observers can measure nonzero entropy slopes in both directions. Their complete local field readings can agree even when the total field energy slopes differ.** The two preparations have slopes .08042190 and zero in the full field. The cap measurements alone cannot decide whether a source has been added or its correlations have been redistributed.

[Calibration and output](cap_mix.json) · [Replay](cap_mix.py) · [Direct entropy test](test_cap_mix.py) · [Pair reader](../joint_field/pair_region.md) · [Sphere](../joint_field/SPHERE.md)

## What is compared

Use the [Level 3 contact](../joint_field/sphere_input.py) at 84–87, seam 123, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Compare fresh terminal copies immediately at preparation, before a further face step. The archive supplies the wiring and choice of contact. The c5 vacuum, transverse write, preparations and measurement algebra are supplied field experiments. The displacement is the transverse part of the +3-third write with raw flux unchanged. Remove the longitudinal contribution using the word calibration. No stock or controller reading is part of the cap output.

Construct sky directions by normalizing the three lowest nonuniform area-scaled mode entries at each face. Centre on face 40. The four primary caps include 40 and 41, where the circulation changes by +3 and −3. Their total centred flux therefore stays fixed in distribution. The smaller control misses 41. The diagnostic radius in unit-action field times is √(2/mean ν²) = 4.24121963 using the same three frequencies of the effective quadratic energy. This assigns neither a measured proper radius nor seconds.

Each observer retains all face potential differences and centred fluxes in the cap. Use repeated copies for different quadratures. Average over every outcome, including the central total flux Z normalized by the square root of the number of faces. Entropy is the conditional oscillator entropy plus the entropy of Z with fixed Lebesgue convention. Only the control changes that last term.

| Half-angle, radians | Faces | Least conditional symplectic eigenvalue | Entropy derivative, nats | Of which central |
|---:|---:|---:|---:|---:|
| .150 | 2 | .50362421 | .04257186 | .00260787 |
| .175 | 3 | .50134519 | .21517716 | 0 |
| .225 | 5 | .50005808 | .26738167 | 0 |
| .300 | 8 | .50004469 | .28299079 | 0 |
| .350 | 12 | .50002660 | .30955685 | 0 |

## Three ways to take a derivative

In normalized nonuniform coordinates the vacuum covariance is I/2 and the commutator is iΩ in position, momentum order. The effective field cost above vacuum weights each pair of squared quadratures by ν/2. Let z be the full displacement and M the rows of a cap's readings. Write d = Mz, V = MMᵀ/2.

1. With probability t give one displacement z, hiding the random selection. The entropy of the displaced copy alone equals that of the vacuum. The mixture has **right derivative** equal to the vacuum modular cost of the displacement. The [finite-relative-entropy argument](../joint_field/pair_region.md#why-the-reading-is-an-entropy-derivative) also applies to the Gaussian distribution of Z, whose variance is positive. The conditional oscillators are faithful since their symplectic eigenvalues exceed ½. Negative probabilities fail even locally. A shifted quadrature has an unbounded likelihood ratio in one tail.
2. Give a Gaussian random multiple of z of mean zero and variance t ≥ 0. This is a supplied continuous transverse displacement, distinct from a fractional stock. The local covariance is V+t ddᵀ. The vacuum modular observable is quadratic, hence both preparations have the same entropy derivative. Each has full energy derivative Σνⱼ(z²ₓⱼ+z²ₚⱼ)/2 = .08042190.
3. Apply the global quadratic transformation below with **either sign** of t and no random displacement. It gives exactly V+t ddᵀ on the largest cap and thus all smaller caps. For positive t every cap measurement has the same distribution as in 2, since both are centred Gaussian. The complete field energy derivative is zero. A differentiable two-sided variation of the full field about its ground energy must have this property.

To evaluate the table, subtract the conditional regression on Z and whiten the position covariance. Rotate the oscillator momenta and positions together to diagonalize their momentum covariance. Each resulting pair has variances 1, m². For displacement components a,b in these axes its modular cost is (ma²+b²/m) atanh(1/(2m)). Add d_Z²/(2 var Z). This follows by squeezing each pair to equal variance m and taking the negative logarithm of the thermal density. The regression must also be applied to the displacement. The tests independently difference the actual Gaussian entropies after conditioning at both signs of t, including the induced cross covariance.

## Why one physical transformation covers both signs

Use M of the largest cap. Put A=MΩ, p=Aᵀ(AAᵀ)⁻¹d. Take the least-norm b with Mb=d and Ab=0. The solution exists because the local uncertainty matrix V+iMΩMᵀ/2 is strictly positive. Equivalently, M restricted to ker A has full row rank by the Schur complement. The code checks the two equations directly.

Set H=p bᵀ+b pᵀ, S=exp(sΩH) and α=bᵀΩp=dᵀ(AAᵀ)⁻¹d>0. Then

    MΩH = d bᵀ,     bᵀΩH = α bᵀ,
    MS = M + η d bᵀ,     η = (exp(αs)−1)/α,
    MS Sᵀ Mᵀ/2 = V+t ddᵀ,     t = η + η² ‖b‖²/2.

Use the root continuous at zero. All primary central rows are unchanged as operators. The transformation is symplectic because H is symmetric. The energy derivative vanishes since the frequency matrix commutes with Ω and the trace of an antisymmetric matrix times H vanishes. This transformation acts also outside the cap. It is a comparison apparatus, with no claim that settlement supplies it.

The full uncertainty matrix on the largest cap stays positive for t above −.001475068… by the rank-one inverse formula. At −.002 it has a negative eigenvalue. At ±.001 the construction works. The complete excess energies at −.001 and +.001 are .000037719 and .000017588, respectively. The random-displacement comparison at +.001 costs .000080422. Looking only at the largest cap loses the distinction exactly.

## Scope and replay

The construction supplies an entropy variation at fixed central flux on nested registers. It tests a full-field energy inference. It leaves open a common **regional** stress kernel, the exterior contribution and the survey of proper area at fixed volume. It does not infer attraction. The numerical calibration checks the raw angle cuts with margin above 10⁻⁵ radians. Allow 10⁻⁷ absolute numerical tolerance per slope and radius for this comparison, conditional on the chart, preparation and reader. Direct differences at steps 10⁻⁶ and 2×10⁻⁶ agree at this tolerance. This is a numerical check, without certified intervals or finite sampling precision.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.cap_mix"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_cap_mix"
~~~
