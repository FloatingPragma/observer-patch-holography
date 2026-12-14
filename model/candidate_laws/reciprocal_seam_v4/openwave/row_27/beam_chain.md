# Can the five observers infer optical area from the first tag strengths?

**The two directions agree, yet the strengths fail a four-station optical comparison.** Treating the transmitted fraction as inverse beam area fails even if the beam can shear and each station has its own gains. Giving every pair a separate fixed efficiency still leaves a testable prediction. The one-percent preparation then requires substantial directional asymmetry in an independent optical survey.

[Replay](beam_chain.py) · [All 20 directions](beam_chain.json) · [Independent checks](test_beam_chain.py) · [Two-link receiver](../row_26/first_replies.py)

## 1 and 2a · First arrivals on the same five

Use indices 0 to 4 for **291, 290, 481, 483, 480**, in this order. Use the [Level 4 preparation and closed exterior](../row_26/shared_relays.md) from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a simulated follow-up. Keep the other simultaneous contacts live. With all charges equal, electric phases are common. Each holder counts continuing records from release.

Use the [stationary preparations](../row_26/live_source.py) named reference, uniform and their mixture with 1% uniform. Each returns after BA. Replace the sender's stock by a random colour ray from the twelve settings or an independent uniform blank immediately before the intended contact. This is at age zero for A and one for B. The replacement and aligned frames are supplied. With fresh trials, ask for a match at the first possible arrival, one count per link after the send. Earlier answers cannot depend on the tag by the contact order. Each probability includes all attempts.

Write C = (tag hit − blank hit)/(2/3). The blank returns 1/3. For these preparations C agrees in both directions and by number of links to the displayed precision. The checks use every directional entry separately.

| Preparation | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| Reference | .500000 | .208954 | .068718 | .007343 |
| One percent | .500000 | .209268 | .069136 | .007810 |
| Uniform | .500000 | .240385 | .110577 | .054087 |

## 2b · A distance test without fitting any station gains

Test one regular ray through the ordered stations in each preparation. Assume static or equivalent repeated paths, common affine normalization, a symmetric transverse tidal matrix, two screen directions and no conjugate point from the first station through the last. Let Dᵢⱼ be the square root of the absolute determinant of the screen displacement per initial angular perturbation in that normalization. Reversing the ray gives the transpose up to sign by the conserved Jacobi Wronskian. Allow positive source and receiver factors at each station, including clock conversion, fixed across partners and appointments within a preparation. Test

    Cᵢⱼ = sourceᵢ receiverⱼ / Dᵢⱼ².

Thus dᵢⱼ = (Cᵢⱼ Cⱼᵢ)^(−1/4) equals Dᵢⱼ up to one factor at each endpoint. On any ordered four a,b,c,d these factors cancel. Regular propagation requires

    Z = (Dab Dcd + Dad Dbc)/(Dac Dbd) ≤ 1.

**Derivation.** Let E solve the two-dimensional Jacobi equation E″ + T E = 0, T symmetric, E(a)=0 and E′(a)=I. Until a conjugate point E is invertible past a. Symmetry gives EᵀE′ = E′ᵀE. Define Kᵢⱼ as the integral of (EᵀE)⁻¹ from i to j. Differentiating E(j) Kᵢⱼ E(i)ᵀ verifies the same equation with value zero and derivative I at i. Thus for a < i < j,

    Dᵢⱼ = Daᵢ Daⱼ √det Kᵢⱼ.
    Z = (√det Kbc + √det Kcd)/√det(Kbc + Kcd).

For positive matrices, reduce Kbc to I by congruence and diagonalize Kcd with eigenvalues u,v. The squared denominator exceeds the squared numerator by (√u − √v)². Equality includes shear-free optics, the scalar Plücker identity.

**Observed failure.** Substituting d for D gives Z from 1.191 to 2.348 over all five quadruples and all three preparations. At absolute error .0001 per hit probability every lower bound exceeds 1.184. On 0,1,2,4 at the reference it exceeds 2.30. Even a positive extra factor per pair would need a largest-to-smallest ratio above 2.30 on this set, since each distance picks up the square root of that factor. Flat, sine and hyperbolic-sine distance controls give equality. The two transverse solutions sine and hyperbolic sine together give a strict allowed inequality.

## A held test even with an arbitrary fixed correction per pair

Allow an extra multiplier for every directed pair, held across preparations. Compare a,b,c,d = 0,1,3,4. Let α,β be the two positive terms of the true reference Z. Divide each measured d on a changed preparation by its reference value. Substitute these ratios into the two terms of Z to get X,Y. All fixed pair factors and all station gains cancel. The new geometric sum must be Xα + Yβ.

At .00001 absolute error per hit, direct rational bounds on the fourth powers give these intervals.

| Change from reference | X | Y | Required α if shear-free |
|---|---:|---:|---:|
| One percent | 1.00509 to 1.00710 | .96994 to .97966 | .740 to .860 |
| Uniform | 1.6078 to 1.6105 | .5510 to .5546 | .421 to .425 |

For shear-free optics α + β = Xα + Yβ = 1. Calibrating α = (1−Y)/(X−Y) on the uniform comparison fails on the held one percent. This persists for **every common positive power** of d. Raising X,Y to p > 0 gives

    α/(1−α) = (1−exp(−p t r))/(exp(p t)−1),   t = ln X,   r = −ln Y / t.

The expression increases with r and decreases with t, as seen by dividing numerator and denominator separately by t. The one-percent test has smaller t and r > 2 while the uniform comparison has r < 2.

**Could the stations lie in another order?** With station gains alone, every one of the 24 orders of 291, 290, 481 and 483 gives Z > 1.253 on each preparation at .0001 per hit. This excludes every placement of all five along one regular ray, even allowing shear and a different order on each preparation. With extra pair factors held fixed and a common order, the shear-free comparison on 0,1,3,4 still fails. Reordering merely permutes the three distance products. The denominator's change factor must be a positive weighted average of the other two. The table strictly orders the three factors as Y < 1 < X after normalization, even after a common positive power. Only the original denominator can work, leaving the same incompatible weights up to interchange.

**A directional prediction if shear is allowed.** Return to inverse area. Regularity requires α + β ≤ 1 and 1.6078α + .5510β ≤ 1. The maximum of 1.0071α + .97966β occurs at the intersection, where α < .425. Hence the one-percent Z is below .991322. For its integrated matrices from 290 to 483 and 483 to 480, with vertex 291, let u ≥ v be the generalized eigenvalues above. Then

    Z⁻² − 1 = (√u − √v)² / (1+√(uv))²
             ≤ (√(u/v) − 1)² / (4√(u/v)).

Consequently **u/v > 1.69**. This is a necessary asymmetry of two integrated optical responses. It is neither a measured local shear nor sufficient to realize the full data. A calibrated transverse survey below that ratio would reject this remaining interpretation.

The tests propagate the twelve rays directly in both directions along the whole path and check the deposited two-link calibration. Probability errors above include all assumed preparation and detector error, and the bounds allow for rounding. Ordered optical placement, a reciprocal ray and inverse-area transmission are extra hypotheses. Partner-dependent gains changing with preparation, material interference, different paths or a caustic can break them. The readings supply no independent proper area, volume, bend or gravitational mass.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.beam_chain"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_beam_chain"
~~~
