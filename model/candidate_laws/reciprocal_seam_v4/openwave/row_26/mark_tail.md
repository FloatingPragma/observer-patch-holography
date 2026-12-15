# Two central marks test the exterior tide

**A second scalar returning at the centre would sample the angular Weyl curvature on one sphere between the two marks.** For the proposed positive exterior mass the change must have positive sign. The actual third-colour probe on the signed launch gives a small **negative** response in the examples below. In the independent-channel field limit its response to the source vanishes. Using the **same colour as the source** can reverse the finite signal, but the limiting null extends to all bounded linear combinations specified below. Identifying the bare currents with a freely propagating test scalar on that nonzero-mass geometry would fail this comparison.

[Receipt](mark_tail.json) · [Calculation](mark_tail.py) · [Checks](test_mark_tail.py) · [Signed source](mark_limit.md) · [Scalar normalization](../row_28/current_field.md) · [Local phase test](mark_phase.md) · [Smooth probes](mark_smear.md) · [Two-rim implication](sky_tide.md)

## 2a · An early intervention and a late sign

Use the same wide signed excitation of **colour 2** on the E and D paths, the same compensating exterior and zero internal flux. C collects reports from E1542…1545 and D1542…1545. They count continuing writes in pairs. Hold the calibrated delay marks a and b fixed, increasing m, with N sweeps per comparison unit. These are prepared numerical follow-ups. The launch and sign comparisons require supplied local settings and phase alignment.

* At a, independently at one E and one D tap, use (I−iσG)/√2 with fair independent signs σ and G interchanging 1 and 3 while fixing 2. Do not measure the launch.
* At b take X on one E tap and Y on one D tap, or the reverse, on fresh copies. Use the 1,3 quadratures of [the single-contact test](mark_phase.md), counting 2 as zero. Keep every trial. Multiply the **joint** answer by minus the two early signs' product. Add the two setting means.
* Sum over all four tap indices with the known launch and terminal profile weights E=(1,1,0,0)/√2 and D=(1,1,−1,−1)/2. Compare to a blank run.

The result is Im W with W=⟨J₃(b)J₃(a)⟩, J₃=X(E)⊗X(D). Indeed X+iY lowers 3 to twice 1. No 3 is present before the kicks, so only the double emission on the ket survives both lowerings. Averaging with the two signs selects the untouched bra. This identity includes blocked senders. The [blank calibration](two_tails.md) gives zero for every lag ≥2 and −1/2 for lag one.

Use Z=4N²ab Im W, the sampled **8π** times retarded response in that normalization. On one guide pair let ξ be the load and BΩ the unnormalized occupied component, with ν its squared norm. Write C₃=⟨BΩ,J₃(b)J₃(a)BΩ⟩. The probe leaves the number of 2s unchanged, hence

    W = (W₀ + ξ C₃)/(1+ξν),        Z′(0) = 4N²ab Im(C₃−νW₀).

The replay evolves the early and late insertions towards their midpoint and sums the coherent launch amplitudes. Each column needs at most one 2 and one 3 per path. They exchange with each other on a common active bond, with no double occupancy. [Direct kick and sector tests](test_mark_tail.py) check this calculation.

| N | a, b | Source E from independent signs | Im W at unit load | Z′ on one pair | Geometric Z′ per unit mass |
|---:|---|---:|---:|---:|---:|
| 160 | 3/8, 5/8 | 6.2250 | −5.620 × 10⁻⁷ | −.015064 | 120 |
| 160 | 5/16, 11/16 | 6.2250 | −1.700 × 10⁻⁷ | −.004178 | 32.593 |
| 960 | 29/60, 31/60 | 13.8122 | −5.849 × 10⁻⁷ | −.616475 | 53940 |

N=160 is a coarse three-term source control. The last trial uses the 960-sweep calibration and sweeps 344 and 376. Errors below 8 × 10⁻⁸ per assembled Im W would resolve all three unit-load differences from blank. This is a requirement, without a claim of achieved precision. Multiplying just the joint 2,3 sector on each visited edge by i changes the first slope to **+.230624**, with identical blank and unprobed pulse. A sign at one mesh can thus come from contact scattering.

## Repeat with the source's own current

Use the same 1,2 quadrature X as the source on both paths. At a use a signed kick (I−iσX)/√2 on E and **measure X** on D. At b measure the two terminal X signs. Multiply both terminal answers by the early D answer and σ. Add the result from a fresh series with E and D exchanged. Keep all signs and use the same real tap weights. These are separate trials from the colour-3 test.

For a terminal X called B and earlier X called A on one path, the signed kick measures [B,A]/(2i), and the signed projective result measures {B,A}/2. Multiplying the respective operators on the two paths and adding the exchanged roles gives [BᴱBᴰ,AᴱAᴰ]/(2i), even on entangled inputs. Thus C measures Im W for the **original current**. The load formula still holds by colour-2 parity on E. An early flip can remove the 2, yielding the blank, or add an identical 2, giving the symmetric two-mark propagation. The [tests](test_mark_tail.py) check the full response matrix for three launch times using binary words, both signed kicks and both early measurement outcomes.

In table order the same-colour slopes are **−.036119, −.009706, +.141375**. Even the sign on the last mesh depends on the probe. This is a driven response in the preparation's own field. Interpreting that response as a spectator Green function requires a separate justification if changing the field also changes its source.

## A uniform obstruction for linear probes

Normalize a single field sample at a as aN/(2√π) times a real unit-weight sum of guide currents (sum of squared weights one). This follows from the [field normalization](../row_28/current_field.md). Hence 8π times the real retarded kernel at b>a, namely twice the ordered imaginary part times 8π, is 4N²ab Im W for matched angular weights. As an orientation check strip off ab and use both orders. Im W at lag ±1 is ∓1/2. Summing against a smooth test H with spacing 1/N gives 2N[H(−1/N)−H(1/N)] → −4H′(0), agreeing with the commutator from −1/[4π²(s−i0)²]. Only positive separated delays are used in the return.

Write A,B for the two normalized probes, each a real linear combination of bounded guide currents at arbitrary times. Let Aⱼ, Bⱼ group terms by independent path pair, and let K_A be the ℓ² norm over j of the sums of absolute coefficients on each pair. Require K_A,K_B=O(N), as for point samples with arbitrary unit angular weights or smooth windows of bounded total weight. This excludes unbounded amplification. Use the [common hidden sign](mark_limit.md#the-actual-collective-launch) and load t wⱼ in pair j.

* Different pairs commute exactly. So only [Bⱼ,Aⱼ] enters, regardless of correlations between pairs. Each pair's marginal is the mixture of blank and occupied with occupied probability t wⱼνⱼ/(1+t wⱼνⱼ).
* Every E,D current has norm at most √8. By the difference of two normalized expectations and Cauchy–Schwarz, the magnitude of the change of 8π times the retarded reading is at most **256π t K_A K_B max νⱼ max wⱼ**. For point samples the corresponding slope bound is 64N²ab max νⱼ max wⱼ. It covers shared colours, different real direction weights at each end and simultaneous overlap with the source. With identical profiles and matched weights √wⱼ the slope is exactly the single-pair slope times Σwⱼ².

The source norms stay bounded. Thus this response vanishes uniformly when N² max wⱼ→0, although the calibrated energy need not vanish. Fix the identification, controls and linear probes across loads. The bound does not cover a source-dependent choice of apparatus, nonlinear readout or interactions between guide pairs.

**What correlation would need to survive?** In blank expectations write S=Σ√wⱼ Sⱼ for the centred source insertion creating the one occupied amplitude per pair in the first-order expansion. Then

    ∂ₜ Im ⟨BA⟩ at zero = Im [⟨S† B A S⟩ − ⟨S† S⟩⟨B A⟩].

Indeed this is a commutator identity. An off-diagonal source index leaves one untouched pair with a single centred insertion. This argument does not drop the coherent terms in the real covariance. The two remaining pairings ⟨S†B⟩⟨AS⟩ and ⟨S†A⟩⟨BS⟩ are complex conjugates. Consequently only an imaginary **connected four-point function** can supply the proposed change, even with the very same scalar insertion. Joint Wick convergence of these four smeared insertions would already rule it out, without assuming a particular refinement rate. Separate two-point limits alone do not.

## 2b · Why the two readings would distinguish a common metric

Independently require a canonical conformally coupled **test** scalar in a smooth spherical metric, with retarded kernel G solving (□−R₄/6)G=+δ_g. Use the increasing-m ordering of [the two-tail test](two_tails.md). Assume a regular centre, a causal diamond with no extra paths or boundary reflections and a differentiable perturbation of unit de Sitter. In radial null coordinates write

    g = L²(−dt²+dx²) + r²dΩ²,      x=0 at C,
    L₀=sech x,     r₀=tanh x,     t at C = log m on the blank.

For a central point source the angularly constant kernel times r obeys the half-line wave equation with operator −∂ₜ²+∂ₓ²−V away from the vertex. Direct substitution gives

    V/L² = □₂r/r + R₄/6 = C_θφθφ.

Here □₂ uses the radial two-metric and C_θφθφ is the Weyl component in orthonormal angular directions. The angular sectional curvature is K=(1−|∇r|²)/r² and Ric_θθ=K−□₂r/r, so the last equality is K−Ric_θθ+R₄/6. In particular V₀=0.

The blank outgoing solution is r₀G₀=−δ(t−log a−x)/(4π). At a receiver just off centre at x=ε and t=log b, the first variation of the reduced solution from the potential is

    (1/8π) ∫_{(T−ε)/2}^{(T+ε)/2} δV(log a+y,y) dy,     T=log(b/a).

Indeed the retarded one-dimensional inverse is −1/2 on the interior cone, with the opposite reflected image to enforce zero at the centre for the correction. Their difference cuts precisely this interval on the outgoing ray. Changes to the direct impulse or its normalization have no support at the separated endpoints. Divide by tanh ε and let ε decrease to zero. This yields

    8π δG = (1−r_*²) δC_θφθφ,         r_*=(b−a)/(b+a).

The component is sampled at the meeting sphere of the two blank cones, m=(a+b)/2. No static interior is assumed. A smooth change of endpoint gains or clock labels cannot alter the first variation of an identically vanishing blank interior response. Leakage of the real correlation into the imaginary part, additional scattering potentials and a different spatial identification of the probes need separate controls.

For a stationary vacuum exterior with F=1−r²−2t_load μ/r to first order, the angular curvature changes by 2μ/r³ since K=(1−F)/r² and the Ricci terms in that frame are unchanged. This gives the final column. It is independent of conformal scale drift. For the proposed source calibration **μ=b_gain E**, one response would test the sign and magnitude and a second gives a held ratio. Every interval in the table strictly encloses the pulse. The prediction stays positive for positive normalized windows, for example half-width 1/512 at each end, since the intersection remains in the exterior. The limiting comparison uses smears, so it need not infer a continuum point value from a finite sample.

This distinguishes a common scalar propagation law from the measured bare probe. The angular field construction supplies independent channels and delay labels. It does not establish that the third-colour signal follows the same physical metric as a released body or light. A proposal using additional dynamical coupling or another detector must establish that transfer independently.

Run `.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.mark_tail` and the adjacent pytest module from the repository root.
