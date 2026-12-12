# Two opposite light directions at one section

**Two balanced pairs of changes suffice to recover a uniform area response even when the apparatus cannot send a uniform signal.** On a smooth two-sphere in an Einstein vacuum, a response of −8π in a reciprocal normal frame is equivalent to ΛA = 12π. A response of zero excludes that value in **every** normal frame. There is no need to follow one front through space, assume a round sphere, set the initial shear or expansion to zero, or assume constant spacetime curvature.

On the registered Level 2 sphere, observers recover both independent commands in each of the two pairs. Across all eight sign choices the electric area detector returns the same 160 face units. The zero response rules out this joint interpretation of the two field commands and the detector as the calibrated geometric experiment. The result leaves physical curvature open.

[Measurements](record.json) · [Replay](read.py) · [Controls](test_opposed.py) · [Scalar algebra in Lean](Opposed.lean) · [Three-cut alternative](../front/README.md)

## Which comparison on the surface fixes the strength?

Use the [same Einstein equation and stress convention](../README.md#which-constant-needs-a-measurement) on one smooth closed spacelike two-sphere Σ of proper area A. In signature −+++ take smooth future null normals k and l with k·l = −1. For example, for orthogonal unit station velocity u and spatial normal n take (u+n)/√2 and (u−n)/√2. Lengths and light times use common units.

For any two smooth profiles f,g the observers compare the first area response along gk before and after a small signed normal displacement along −fl. The sign is deliberate. Using +fl instead reverses the mixed reading. Transport the labels and g with the displaced section, and keep k normal, with its **normal component of covariant derivative zero** during this displacement. This fixes the first variation of its boost. A change of the normalization during the comparison can add an expansion term. Let B(g,f) be the derivative of the first area response. The four combinations of signs at amplitudes ±s and ±t give the central mixed difference of total proper areas divided by 4st. A smooth instrument needs a derivative or a controlled remainder. No physical signal to the past is required when comparing neighbouring preparations.

Let P,Q be the two symmetric shape matrices obtained by taking the tangent parts of ∇k and ∇l respectively. Write ζ for the normal connection, so along a tangent vector eᵢ,

    ∇ᵢk = Pᵢⱼ eⱼ + ζᵢ k,       ∇ᵢl = Qᵢⱼ eⱼ − ζᵢ l.

With K the intrinsic Gaussian curvature, the result in vacuum is

    B(g,f) = ∫Σ g Lf dA,
    Lf = −Δf + 2ζ·∇f + (K − Λ + div ζ − |ζ|²) f.

**Derivation.** Use Δ = div grad and curvature R(X,Y) = [∇ₓ,∇ᵧ] − ∇[X,Y]. Take V = −fl. Transported coordinate vectors obey ∇ᵥeᵢ = ∇ᵢV. The metric derivative is −2fQ and the area density derivative is −f tr Q times the original density. Differentiating orthogonality to the displaced section gives ∇ᵥk = −∇f + fζ in the stated transport. In a tangent orthonormal frame at the event put

    X = ⟨R(e₁,e₂)e₂,e₁⟩,     Y = Σᵢ ⟨R(l,eᵢ)k,eᵢ⟩.

The derivative of tr P has a term 2f P:Q from the inverse metric. Commuting derivatives on k gives div(−∇f + fζ) − fY. Varying the second tangent vector contributes −f P:Q + ζ·(∇f − fζ). Differentiating the area density adds **−f tr P tr Q**. The combined shape term is therefore f(P:Q − tr P tr Q) = f(K − X) by the Gauss equation. Tracing the Einstein vacuum equation on the two tangents gives X + Y = Λ. This yields L above. Compare [Andersson, Mars and Simon, Lemma 3.1](https://arxiv.org/pdf/0704.2889#page=7), with their second null normal scaled by two. The cancellation here uses the variation of **area**, including the density term even away from a marginal surface.

On a closed sphere this gives

    B(1,1) = 4π − Λ A − ∫Σ |ζ|² dA.

The divergence integrates to zero. With matter, X + Y equals the Einstein tensor contraction G(k,l), so the right side also contains −8πGₙ∫Σ T(k,l)dA. The stress zero is consequential.

**Which frame?** A reciprocal change k → exp(χ)k, l → exp(−χ)l takes ζ to ζ + dχ. Thus an unmeasured normal frame can lower the reading. Either survey ζ or establish reciprocity of the full mixed response. Indeed

    B(g,f) − B(f,g) = 2∫Σ ζ·(g∇f − f∇g) dA.

If this vanishes for all smooth balanced test pairs it vanishes for arbitrary tests on a small disk. Compensate the two profiles in two mutually disjoint remote disks, using locality. Integration by parts then gives 4ζ·∇f + 2f div ζ = 0 on the disk for every such f. Taking f zero at a point with any prescribed gradient forces ζ = 0. Two tested pairs alone do not prove reciprocity. For **exclusion**, any calibrated B(1,1) above −8π already excludes ΛA = 12π in vacuum.

## Recovering the constant mode with two balanced pairs

A balanced profile has zero integral in the apparatus weight measure. This measure need only be positive on open sets. Choose a smooth partition p₁+p₂ = 1, with each pᵢ zero on an open disk. For each i choose a bump bᵢ of unit integral in a smaller disk there. Set fᵢ = pᵢ − bᵢ∫pᵢ. Choose gᵢ equal to 1 on a neighbourhood of the support of pᵢ and zero near the support of bᵢ. Make its integral zero by adding a bump in the remaining gap. Then

    B(g₁,f₁) + B(g₂,f₂) = B(1,p₁) + B(1,p₂) = B(1,1).

This uses locality of L, even with drift and variable coefficients. One fixed smooth balanced pair cannot recover that integral for all local potentials. Testing arbitrary multiplication terms would require gf = 1 everywhere, impossible because a continuous balanced f has a zero. The minimum concerns fixed pair readings with no prior on the potential.

The finite analogue is exact on a graph. For each pair impose gᵢ(v) fᵢ(w) = pᵢ(w) whenever v = w or v and w are neighbours. Summing the two measured bilinear responses then gives the sum of **all** entries of any matrix supported on those pairs. It may be asymmetric. A hidden term proportional to the product of the two means defeats every balanced test of a nonlocal response. The [tests](test_opposed.py) check that control and all the directed identities. The graph result does not by itself justify replacing smooth local deformations by piecewise constant face settings.

## What the registered law returns

Use the [complete Level 2 chart and free step](../../../../SPEC.md#declared-construction) of release `20261203-electric-seams-v1`. The [receipt](record.json) binds the run manifest and archive digests. These are commissioned field preparations on archived enrolments. This choice of anchors followed inspection of the chart.

Write C for signed seam-by-face incidence and F for the diagonal chart weights. Faces 3 and 70 have dual distance seven. Split the faces at distance three from face 3. For each of the two anchors use p equal to the indicator of the part **away from** the anchor. Compensate f at that anchor. Set g zero within distance one of the anchor and one elsewhere, then balance at the first unit face at distance two. These are zero-mean settings in F. The distance buffers enforce the two graph identities exactly.

| Anchor | Compensation face for g | f at anchor | g at compensation | Nonzero seams of Cf | Nonzero seams of Cg |
|---:|---:|---:|---:|---:|---:|
| 3 | 1 | −266/3 | −148 | 29 | 74 |
| 70 | 62 | −214/3 | −150 | 28 | 74 |

Prepare initial magnetic density sf and a divergence-free electric increment t Cg. The magnetic flux sums to zero. The observers read oriented electric differences at release and one comparison later. On paired preparations with and without the magnetic command, three times the next electric difference is s Cf. Connected face adjacency and the zero-mean convention recover both profiles separately from the signed seam differences. Adding a constant to g gives exactly the same launch. Thus the restriction on the drives is substantive. These are real field coefficients on commissioned copies, with no single-stock preparation claimed.

For each pair and each of the four sign choices, observer 0 and the other rim-1 holders compare two copies, adding a unit circulation to one. The eight parked electric histories all differ. Their **187** measured probe differences each give exactly the original [inverse response](../../operational_endpoint/README.md) 159/160. The resulting chart weight is 160 for all settings. The replay evolves each copy before subtracting. The unchanged response holds for all real s,t by linearity of the free step on this fixed chart. Consequently both mixed derivatives vanish exactly. A [changed-weight control](../../operational_endpoint/record.json) makes the same detector read 317/2.

If these drives and this area meter supplied the two calibrated local variations, their sum would give B(1,1) = 0 even with an unknown common nonzero conversion factor. That requires ΛA ≤ 4π. The proposed strength would require B(1,1) ≤ −8π. This excludes the joint identification. In particular the vanishing response for every setting cannot serve as evidence for a product vacuum. A local geometric operator has a gradient term, with

    B(f,f) − [B(1,f²)+B(f²,1)]/2 = ∫Σ |∇f|² dA.

Any nonconstant smooth f distinguishes it from the identically zero response.

**Physical controls.** In a reciprocal frame a flat round sphere gives B(1,1) = 4π. The round equator of de Sitter gives −8π. The same intrinsic sphere in the [product Einstein vacuum](../README.md#constructed-controls-with-area-4π) gives zero. All three follow from the same formula with different ΛA. The two balanced pairs discriminate their local uniform responses in the finite matrix controls. The independent link from the drives to opposite null displacements and the proper-area response, including its changes, remains open. Nothing here transfers an area to the Level 202 horizon.

From the RER root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/vacuum_source/opposed
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.vacuum_source.opposed.read | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Opposed.lean")
~~~

The Lean file checks the scalar cancellation, locality sum, equality and exclusion. The geometric variation, observer calibration and integration are argued above.
