# Can shortening the clock comparison recover the required gravity?

**Even a perfectly local reading with the radiation boost law gives the opposite curvature sign** if every moving observer uses it directly for the change in proper duration. One rest clock alone leaves a different possibility.

[Source and entropy](current_ball.md) · [Clock hypothesis](modular_dial.md) · [Exact checks](test_local_limit.py)

## 2a · Grant the local limit

Use the two unlabelled scalar preparations. Write δ for their difference of right derivatives at zero drive t. Use the supplied unit de Sitter chart m>0 with metric (−dm²+d**r**²)/m². C and the [nine moving observers](diamond_frames.md) match the same events across arms. Their reference timelike directions u have unit length in the vacuum tetrad and boost γ relative to C.

For a common short proper aperture ε the corresponding flat radius is mε/2 to leading order at fixed boost. The matter entropy slope scales as ε⁴. With fixed positive vacuum variance the unscaled clock effect therefore vanishes. Grant a common ε⁻⁴ rescaling, a smooth limit on a neighbourhood, and identification with the fractional duration change at **fixed chart displacement**,

    ℓᵤ = δ log dτᵤ = −B m⁴ (4γ²−1)/3,     B>0 constant.

For the ideal entropy divided by a common variance C₀ this gives B=π²/(30C₀). The ten readings are hypotheses. Neither the normalization nor the identification with proper time follows from the field. Finite windows need their own boost test.

## 2b · Reconstruct the metric before testing gravity

Writing h=δg, one needs h(u,u)=−2ℓᵤ in the reference tetrad. The ten directions have full rank. They force h=2B δT, where δT=m⁴ diag(1,1/3,1/3,1/3) in that tetrad. Write the perturbed lapse N and spatial scale a to first order as

    N=(1−Bt m⁴)/m,      a=(1+Dt m⁴)/m.
    ℓᵤ=−m⁴[Bγ²+D(γ²−1)],       D=B/3.

In particular the light cones in the original chart must change. If the light readings keep them fixed, this direct assignment already fails. With H=a′/(Na) for increasing m, H=−1+(4D−B)t m⁴. For E=G+3g the comoving orthonormal components are 3(H²−1) and −2H′/N−3(H²−1). Hence

    δE=6(B−4D) δT = −2B δT.

Reversing time orientation leaves this result unchanged. The rest reading alone also permits D=−B, the common conformal ruler giving **+30B**. In the constant-coefficient family, γ=5/3 requires ℓᵤ/ℓ₀ below 29/9 for positive coupling. The radiation reading gives 91/27. The sign of ℓᵤ−(29/9)ℓ₀ survives absolute errors below 2B m⁴/57 per slope, assuming the indicated frame and spatial symmetry. In an unrestricted geometry one needs a neighbourhood and derivative control. Values at one event alone do not determine curvature.

**Event matching.** Set m̄=m+tξ(m), ξ=−(B+D)m⁵/5+c. In these coordinates the same metric has conformal denominator m̄+t f(m̄), with f=(B−4D)m̄⁵/5−c. A common smooth relabelling adds a Lie derivative of the background E, which vanishes. Separate changes to the endpoints in each frame need independent calibration and need not give any single h.

**Independent checks.** At a matched event, the [short four-volume coefficient](diamond_frames.md) divided by ℓ₀ in the rest frame would be +1/15, versus −1 for the conformal assignment. If the same local rule holds over the full reference static slice of a cap, the [fixed-volume variation](ball_metric.md) gives δArea|V=+B s/π with regional entropy slope s>0. Indeed for f=αm⁵+constant the ratio is −15α/π. With the same entropy subtraction and transfer to that cap, the stationarity residual is s(1+ηB/π)>0 for every positive area coefficient η. No such volume or area has been observed here.

**Which assumption could change the result?** Shrinking a common aperture again only changes the overall positive calibration. Allowing B=B(m) with the same boost rule gives δE₀₀/m⁴=−2(mB)′ in the comoving tetrad. Constant positive coupling κ requires B=d/m−κ/2, which also gives the correct pressure. The d/m term alone is a coordinate change. Such a calibration can stay positive on a bounded interval, but choosing it to obtain κ supplies the answer. A clock measuring a reciprocal quantity, a different aperture selection, or a response using reports from other sites needs an independent operational derivation.

Run `.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_local_limit` from the repository root.
