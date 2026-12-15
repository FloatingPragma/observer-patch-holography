# Which source comparison needs only one curvature test?

**One local scale variation would fix the density and directional pressure contrast below, even allowing any finite number of powers of the wave operator on curvature.** It works because the measured change in the squared field is nonzero and harmonic in the supplied geometry. This is a conditional prediction. The physical variation of the metric and a pressure reading on these same preparations remain open.

[Guide signs and calibration](harmonic_stress.json) · [Reconstruction](harmonic_stress.py) · [Checks](test_harmonic_stress.py) · [Local metric test](inside_metric.md) · [Tilted regions](tilted_cap.md)

## 2a · Two profiles from the signs

Use the field-0 [five-write trigger](two_tails.md) at pair 24 on Level 202 group 4077605815, radius 13952, release `20261203-electric-seams-v1`. The receipt pins its manifest and the calibration file. Write A=αm+b·r for that rate divided by the square root of the first determinant. Thus α²−|b|²=1. Take the third spatial unit vector along b, the first along its cross product with the original third axis and the second completing a right-handed frame. Call the first two projections of r **x,y**. In the common delay chart choose

    P = 1+x²−y²,       ψ₊ = (P+A)/2,       ψ₋ = (P−A)/2,       Φ± = A ψ±.

Both ψ solve the flat wave equation. Use the [scalar displacement apparatus](current_ball.md) for each profile, with an unreported fair overall sign if desired. At equal squared displacement amplitude subtract the minus arm from the plus arm, retaining all trials and using the same vacuum subtraction. The normalized diagonal difference is

    U = δ⟨Φ²⟩ = A²(ψ₊²−ψ₋²) = A³ P.

Here is a finite check of the **profile input**. As in the [current experiment](../row_28/guide_current.md), take independent E and D paths. For maximum lag four they have 24 holders each. Holders 10 through 13 report terminal X and Y signs on fresh copies. Stop after two continuing records per sweep. Let h(n)=2 Im Wₙ from the product of the two weighted returns. It is −1 at lag one and zero at all later lags before the ends matter. The opposite order supplies the opposite sign. Holding every exchange gives no signal.

For direction ν and z=m−ν·r prescribe the displacement primitive divided by 2π,

    g±(z) = z/2 ± (α−3b·ν) z²/4 + (5/4)(νₓ²−νᵧ²) z³.

Use this prescription on [1/4,3/4] and a smooth cutoff inside (0,1). Two separated smooth bumps outside the plateau can set the zeroth and first moments of each primitive to zero. This gives zero moments through degree two for its derivative. Only the region 1/4 < m−|r| and m+|r| < 3/4 and variations compactly contained there are used.

At N sweeps per unit, weight g±(z+j/N) by −N sign(j) h(|j|)/2. Lags through four give the centred difference exactly. No omitted lag in the long-path limit contributes, by the current identity. Average over six axis directions carrying total weight 19/144 and the 24 signed permutations of (0,3,4)/5 carrying 125/144, equally within each set. The second and fourth angular moments are the uniform ones. In particular the average of (νₓ²−νᵧ²)(ν·r)² is 2(x²−y²)/15. This gives ψ±. The centred difference error from the cubic cancels because the average of νₓ²−νᵧ² vanishes.

The reconstruction samples m=1/2,r=0 and a symmetric derivative stencil with step 1/32. Every delay is on the grid at N=160 and 320. The results for ψ₊ and ψ₋ are .75690001 and .24309999. Both give the same derivatives as the continuum calculation to numerical precision. For an absolute error ε in each h, the eight nonzero-offset samples cost at most 4N·1.15ε in a profile, since |g±|<1.15 throughout the plateau. The first and second differences amplify this bound by 32 and 1024 respectively. The short tapes test a linear response. They do not implement a whole Weyl displacement or measure a renormalized quantum stress. The independent-direction limit, pulse controls, choice of clock and metric interpretation remain the [field assumptions](../row_28/current_field.md).

## 2b · Why higher curvature derivatives disappear

Assume the local scalar potential F(R,□R,…,□ᴺR) has the conformal value R/6 on this constant-curvature reference. Let cⱼ be the partial derivatives of F−R/6 there. Keep the canonical kinetic term and the same subtraction for both arms. At first metric variation, δ(□ʲR)=□ʲδR, since variations of □ annihilate constants. Compact metric tests inside the profile domain let us integrate by parts without a rim term. The extra potential contribution is proportional to

    ∫ √|g| U Σ cⱼ □ʲδR = ∫ √|g| (Σ cⱼ □ʲU) δR.

For g=η/A² one has □A³=0. The transverse harmonic P obeys □P=0 and ∇A·∇P=0, hence **□U=0 throughout the region**. Only c₀ survives. The constant profile q=0 of the local metric test has δR=24 in a neighbourhood of the null intersections. The normalized retarded slope equals c₀ times a strictly positive factor, about 23.9112 at the central pair. A physical zero slope in that experiment would therefore fix this entire local contrast. A plateau ψ=1 compared with no displacement instead has U=A² and □U=2U. It retains sensitivity to c₁.

At the central point use the orthonormal frame of g obtained by multiplying the following flat vectors by A. The time vector is (α,−b), the transverse vectors point in x and y and the last is (−|b|,αb/|b|). With positive pressure defined as the spatial diagonal of T in this frame, the predictions are

| Contribution | Density | Pressure x | Pressure y | Pressure along third axis |
|---|---:|---:|---:|---:|
| Conformal | 0 | −A⁵/3 | A⁵/3 | 0 |
| Extra per c₀ | −12A³ | −2A⁵ | 2A⁵ | 0 |
| Conformal, computed | 0 | −.011936 | .011936 | 0 |
| Total if c₀=1/12 | −.135638 | −.017904 | .017904 | 0 |

These are differences between arms, so a negative density entry does not assert negative absolute energy. In the flat conformal description the first derivatives give equal kinetic terms at this point and the improvement acts on AP. Its transverse second derivatives are ±2A. Conformal transport and projection supply A⁴. Independently, the calculation differentiates the recovered profiles and uses the canonical tensor for Φ plus (G U+g□U−∇∇U)/6, with G=−3g. The extra tensor per c₀ is Ric U+g□U−∇∇U, with Ric=3g. Its density follows from ∇ₙ∇ₙU=9U and Ricₙₙ=−3. The tests recover U=.13563830 and |□U| below 3×10⁻¹⁴.

The cancellation is local to the specified contrast and finite class of potential terms. It does not cover arbitrary derivative couplings to the field or terms on a moving boundary. For an independent test one needs calibrated normal and transverse work readings on these same two arms. A changed trigger alone supplies no such measurement, gravitational strength or catalogue mass.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.harmonic_stress` and test `test_harmonic_stress.py` from the repository root.
