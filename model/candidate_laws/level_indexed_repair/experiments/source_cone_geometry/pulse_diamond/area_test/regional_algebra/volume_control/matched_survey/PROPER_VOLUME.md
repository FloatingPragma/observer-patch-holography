# Can the boundary area change at exactly fixed proper volume?

Yes. Two effective descriptions can give the observers identical clock readings and exactly the same enclosed proper three-volume, while predicting opposite changes in boundary area. The following control tests the implication from timing, causal order and volume to area. It applies to a finite survey whose observers leave an open part of the boundary unsampled. The chart and its spatial slices are supplied for the control. [Opening 1501 comparison](../README.md)

## A calculation with a fixed region

In flat 3+1 spacetime let the surveyed region be the box D = [−1,1]³ on each constant-coordinate-time slice. Its volume is 8 and its surface area is 24. Place timing observers at its eight corners and centre. They can exchange light, measure bearings and date each return. Compare the original metric with Ω² times that metric, using the same observer trajectories, region and slices. Write

    Ω³ = 1 + ε (f − g),       |ε| ≤ ½.

The positive bump f is centred on the middle of the right face. Half of it lies inside D. The compensating bump g is half the height of f, has the same shape and lies wholly inside D. Their supports are disjoint and avoid a neighbourhood of each enrolled clock. The two integrals over D are exactly equal. The volume element is multiplied by Ω³, so the volume is exactly 8 for **every** ε, on each realization. A smooth time-dependent multiplier between zero and one on ε gives the same identity on every slice during the change.

On the boundary, g vanishes and the area element is multiplied by (1+ε f)^(2/3). Positive ε increases the area and negative ε decreases it. For the explicit profile, set B(u) = max(1−u²,0)⁴. Take the product of three copies in coordinates of half-width ⅛, centred at (1,0,0) for f and (½,0,0) for g. This profile is C³. Smooth compact bumps give the same exact volume cancellation and area signs. The exact initial area derivative is 2048/297675. The polynomial check bounds the finite changes by monotone integration with rational endpoints.

| ε | Proper volume | Enclosure for the area change from 24, rounded outwards |
|---:|---:|---:|
| −½ | 8 | [−0.003771, −0.003485] |
| +½ | 8 | [+0.003179, +0.003431] |

The ambiguity also covers the **magnitude** of a prescribed finite area difference. Multiply f by a positive integer n and compress only its coordinate normal to the face by the same factor. Its half-integral inside D stays fixed, so the same g cancels it. On the square |y|, |z| ≤ 1/16 of the right face the new f is at least n(3/4)⁸. At ε = ½ this square alone gains at least [(1 + n(3/4)⁸/2)^(2/3) − 1]/64 units of area. That bound exceeds 3 at n = 65,536 and grows without limit. Varying ε continuously from 0 to ½ realizes any given positive gap for sufficiently large n. Assigning the two descriptions in reverse exchanges the sign. The construction allows arbitrarily large local gradients. An independent bound on focusing or spatial variation would restrict this freedom.

## Which measurements agree?

**2b · Clock and optical control.** Ω equals one in an open neighbourhood of each enrolled worldline. Local proper clock intervals and their calibration agree. Null paths and causal order survive a positive conformal change. In particular an affinely parametrized null tangent k for the first metric satisfies ∇′ₖk = 2 k(log Ω) k in the second. Reparametrization gives dλ′ = Ω² dλ along the same path. Matched send, reflection and receipt events therefore have the same local dates when the apparatus at each endpoint is undisturbed. So do received pulse spacings and local angles for the same emitted directions. The integral of the affine parameter along a path can differ. A finite probe trajectory is also preserved when the perturbation vanishes on a neighbourhood of that entire trajectory.

**A reading that separates the descriptions.** On a static plateau, add a stationary emitter at the middle of the right face. Give it an independently calibrated pulse period on its own clock. The centre observer’s received period divided by this emitted proper period is ∛2 on the negative arm or ∛(2/3) on the positive arm. The emitter’s clock advances by Ω times the coordinate interval there, and successive null pulses have equal coordinate travel times. This emitter samples a previously unsurveyed place. The clock comparison requires identifying such an observer and calibration in a proposed physical application.

In the native 1501 trials, 444 reports whether a chosen launch reached its receipt. Observers 45 and 66 both record the answer. The change in copying routes accounts for that recorded difference. The box calculation concerns what clock and null records alone can determine about a reconstructed surface, even granting exact branchwise volume. It assumes freedom to vary the conformal factor on an unsampled patch and in an interior region. A separately proved source-to-focusing law or a calibrated area survey covering that patch would supply additional restrictions. Applying the construction to a specific fitted chart requires two unsampled supports of the stated kinds. Requiring a prescribed stress tensor further restricts the allowed metrics. [Source and detector readings](../../../volume_matching/paid_cut/matched_emission/bundle/return_report/README.md) · [Conformal and focusing controls](../../../../../README.md)

## Which focusing condition would exclude both alternatives?

On a static plateau choose the flat null line along z through the face centre, with λ = z and the original tangent k. The entire change is within −⅛ < λ < ⅛. Write q = 1/Ω there. In four dimensions the conformal Ricci formula on this flat ray gives Ric′(k,k) = 2Ω q″. The new affine tangent is k′ = k/Ω², with the same normalization as k outside the bump. Thus

    ∫ Ric′(k′,k′) dλ′ = 2∫ q q″ dλ = −2∫ (q′)² dλ < 0.

There is no endpoint term because q′ vanishes on both edges. The finite integral over the support already equals that on the complete ray for a static perturbation. Even an **averaged** nonnegative null-convergence requirement on this ray would exclude both area changes in this family. For an independently calibrated, twist-free ray bundle before a caustic, the optical expansion at entry and exit and the integrals of squared expansion and shear determine the Ricci integral through the null Raychaudhuri equation. This identifies the additional comparison a focusing premise must control. The launch and hit counts at 444 record reachability. A measurement of expansion and shear would need resolved transverse separations and affine calibration on the same rays.

Run `python3 -I -S -B proper_volume.py` here for the exact volume, analytic derivative and rational area enclosures. [Calculation](proper_volume.py)
