# Vary entropy and measure volume with the same six observers

**There is an exact entropy–volume bound for a geometry of the comparisons. In one operational convention we also get a positive fixed-volume entropy balance on four different cuts.** A change of shape in flat space accounts for these results. The missing identification is with proper distances, volumes and stress in the spacetime reconstructed from clocks and light.

[Measured quantities](dual_face.json) · [Experiment](dual_face.py) · [Independent checks](test_dual_face.py) · [Ceiling proof in Lean](ColourBalance.lean) · [Recurring source](steady_dual.md) · [Operational calibration](dual_meter.md) · [OW-26 implications](../GRAVITY_PLAN.md)

## 2a · What changes in the experiment?

Observers 288, 291, 290, 481, 483 and 480, in that order, use the [Level 4 guide](six_radii.md) of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the two parked lowers, exterior, electric writes and all turns. Count continuing records including waits. The archive supplies the contacts. These are simulated follow-ups with controlled preparations and aligned colour measurements. Use one terminal setting and retain every trial. The independent replay checks the 012 experiment after two registered visits by supplying its inverse image at release. No intervening observer records a colour.

Manipulate the probabilities of the [determinant preparations](three_balance.md) without revealing the choice. Entropy is inferred from the resulting frequencies. For each of the four divisions 012, 013, 024, 034 and their complements, record the three internal colour coincidences. In a singlet these determine the determinant probability p. On the chosen face its two octet copies are equiprobable. The invariant entropy in nats is S=H(p)+(1−p)ln 2 with H the binary entropy. The [checks](test_dual_face.py) verify the 17 occupied eigenvalues on 012 directly. For a general singlet include the actual entropy of the two copies.

Separately pair each site i with its reflection 5−i. Represent a reported name by the corresponding unit indicator xᵢ. Keep the signed differences zᵢ=(xᵢ−x₅₋ᵢ)/2 and tabulate the 3×3 matrix Gᵢⱼ=mean(zᵢ·zⱼ), i,j=0,1,2. This is a comparison across repeated words. A single word lies in a two-dimensional colour plane. Three independent contrasts can exist in the space of reports over all trials.

We tested two readings of these differences. Both project out information shared by mirror partners. Neither assumes the individual odd frequencies are distances. [Inverting those frequencies](reverse_ranges.md) fails all fifteen ways to pair the six stations.

* **Direct.** Use the three differences as vectors with Gram matrix G.
* **Dual.** Use them as responses. A unit change of one mean with the other two held fixed has the dual norm. For a positive definite G the [minimum cost of a change in the recorded distribution](dual_meter.md) has matrix G⁻¹. Two independent flags on each trial measure this cost. A conditional change of distribution differs from a mechanical displacement of an observer.

With either matrix M, take the six points ±eᵢ with inner product M. This declared survey gives the octahedral volume V=4√det(M)/3. Measure each triangular area from the two edge differences in this metric. These quantities use comparison units. There is no conversion to metres.

[Interactive shape](shape.html) · [Change the preparation or wait](shape_clock.md) · [Field calibration](field_shape.md) · [Catalogue applicability](catalogue_shape.md)

## First dial · let the volume change

Use the two preparations steady before **and** after every visit. They have G=(1−p)I/2. There is no size adjustment on this dial.

| Determinant rate | Regional entropy | Direct volume | Dual volume |
|---|---:|---:|---:|
| 1/17 | .876092 | .430428 | 4.130258 |
| 1/9 | .964963 | .395062 | 4.500000 |

The direct volume changes by a factor (17/18)^(3/2) and the dual volume by its reciprocal. Both charts have the same shape throughout. The readings alone describe two distinct operations. Neither sign selects proper volume. At fixed volume a change that merely rescales this chart leaves the area unchanged.

**Control with exactly the same regional entropy.** On the reference interchange the colours of 481 and 483 at preparation, keeping the mirror pairing fixed. This acts only on 345 and preserves both full half marginals. On the same terminal setting the three eigenvalues of G are now 8/17, 8/17, 5/17. The dual volume has grown by √(8/5) with 012 and 345 unchanged. Thus the entropy of one half alone cannot be a volume meter on arbitrary launches. This control need not remain steady.

## Second dial · hold both volumes fixed

Keep g=8/17. For a selected triangle let n be its three signs divided by √3, with + for member i and − for 5−i. An overall reversal interchanges the two halves. Choose h=127/128, 1 or 128/127. Starting from the [steady mixture](three_balance.md), use the weights

    p₀ = 1 − 2g(2h + h⁻²)/3,       t = 3g(h − h⁻²)/2.
    Each of ten determinant products starts with probability p₀/2.
    Add t on the selected product and subtract t/3 on each of the other three transversal products.
    Leave weight 1−5p₀ on the mirror-odd ray.

All probabilities are nonnegative and sum to one. The recipe deliberately holds the determinant fixed. The two signs and the three other faces test the response. The trial frequencies give

    G = g[h I + (h⁻²−h) nnᵀ],        det G = g³.

The two volumes therefore remain exactly .4304278… and 4.1302576… respectively. For the 012 setting the reported results are

| h | p on 012 | S on 012 | Direct area | Dual area |
|---|---:|---:|---:|---:|
| 127/128 | .0439435 | .842968 | .404357 | 1.854795 |
| 1 | .0588235 | .876092 | .407541 | 1.840304 |
| 128/127 | .0734720 | .904749 | .410750 | 1.825927 |

The direct area ratio is h. The dual area ratio is 1/h. The same calculation with each of the other faces as the chosen one has the same response. These are ideal probabilities computed on the registered rule. For example, an absolute error of .0005 on each of the fifteen coincidences bounds the spectral norm of the error in G by .00125, using the three row sums. The smallest eigenvalue here exceeds .46. Hence each metric changes by at most a relative .00273 in quadratic form, with the reciprocal allowance for its inverse. An area changes by less than .28% and a volume by less than .42%. This separates the two extreme area readings. Exact equality of volumes follows from the construction, beyond what a finite sample alone would establish.

The chosen face at a single stop does not establish persistence. A separate [recurring experiment](steady_dual.md) uses modes of the actual free sweep, both visit orders, constant wall pressure and constant total score. Its four responses differ and have the same cancellation on the whole boundary.

## 1 · The finite implication

Every colour occurs twice in each complete word. The signed sum √3 Σ nᵢzᵢ is the chosen face's count vector minus (1,1,1). Its squared norm is twice the number of internal coincidences. The [three-sign identity](three_balance.md) therefore gives

    pₙ = 1 − 2 nᵀ G n.

The triangle spanned by the three selected endpoints in metric M has area squared (3/4)det(M) nᵀM⁻¹n, by expanding the Gram determinant of its two edge vectors. Thus for **every** singlet with G positive definite, in the dual convention,

    Aₙ² = 3(1−pₙ)/(8 det G),        Aₙ²/V² = 27(1−pₙ)/128.

This identity relates different comparisons of the same records. It does not assume that spacetime area is encoded by the triangle. The [instrument controls](dual_meter.md) check the inverse matrix using differences of joint flag probabilities.

### A bound from the entropy of four regions

Write a bar for the average over the four different cuts, counting each complementary pair once. The four matrices nnᵀ sum to 4I/3, so p̄=1−2 tr(G)/3. The arithmetic–geometric mean inequality on the three eigenvalues gives

    V_direct ≤ (4/3) [(1−p̄)/2]^(3/2),
    V_dual   ≥ (4/3) [2/(1−p̄)]^(3/2).

Equality holds for isotropic G. With f(p)=H(p)+(1−p)ln 2, the mean invariant entropy S̄ ≤ mean f(pₙ) ≤ f(p̄). If S̄ lies between ln 2 and ln 3, use the smaller root q of f(q)=S̄ on [0,1/3]. Then p̄≥q and both bounds still hold with q in place of p̄. This gives a direct entropy bound on the two proposed volumes. One must choose the increasing branch. The four regions overlap, so their entropies cannot simply be added as independent observations.

An alternative valid on the whole probability interval uses only a linear bound. Put Δ=(S̄−f(1/17))/ln 8. The tangent bound on each region gives Δ≤p̄−1/17. Thus

    9 V_direct² ≤ 16(8/17−Δ/2)³,       9 V_dual² (8/17−Δ/2)³ ≥ 16.

Both are sharp at the reference. The [Lean declarations](ColourBalance.lean) `face_tangent` and `entropy_volume` verify the entropy support line and the volume inequalities from the averaged line, trace and determinant relations.

### A positive fixed-volume ceiling, with its scope

At the reference determinant, write A★ for the dual area at p★=1/17. Let b=Aₙ/A★. Then 16b²=17(1−pₙ). Both f(p) and b(p) are concave. Their derivatives at the reference are ln 8 and −17/32. Consequently with **η A★=(32/17) ln 8**, every such face obeys

    Sₙ + η Aₙ ≤ f(1/17) + η A★.

The reference saturates all four inequalities together. The [Lean proof](ColourBalance.lean) checks the ceiling including departures from equal octet weights, and the cancellation of first variations. The coefficient follows from the chosen comparison units and the entropy decomposition. It has yet to be measured in independently calibrated proper-area units. This supplies a concrete finite example of the [saturated ceiling implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean), limited to the specified projected regions.

### The control that separates shape from curvature

At G=gI a fixed determinant gives δ tr G=0, so Σ δpₙ=0 and Σ δAₙ=0. The whole octahedron has eight faces. At the two extremes of the second dial its total dual area is 14.722735 and 14.722733, **above** 14.722432 at the reference. The linear response vanishes. An ordinary volume-preserving linear deformation in a flat three-dimensional space reproduces this entire experiment. The inverted matrix fixes the individual-face sign while leaving this alternative intact.

For an Einstein inference the source must fix how the measured dual norm supplies proper ranges, how the tested cut corresponds to the boundary of a surveyed rest ball, and how the same action supplies the stress. The [second moments](action_second.md) recover the missing regional colour comparison even when the mean pressures fail. They still need the material stress identification. The next discriminating reading would be independently calibrated distances or a [shell and interior count](ball_survey.md) on the **same** preparations, with any shape variation accounted for. [First curvature](FirstCurvature.lean) requires only a sufficient margin on those premises. Measuring a microscopic pull is unnecessary.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.dual_face"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_dual_face"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ColourBalance.lean)
~~~
