# What a fourth holder adds to the entropy measurement

**One more pair comparison made jointly with a disjoint pair determines the four sector probabilities.** At the [calibrated reference](joint_regions.md) the new mean is 5/73. The 31-ray preparation also leaves a measurable difference between labels inside the symmetric sector. With that difference retained, local colour reports predict the full first entropy response. No extra rotation average is needed.

[Matrix, detector and entropy checks](test_joint_four.py) · [Reference preparation](joint_regions.py) · [Pair and sector readings](joint_regions.json)

## 2a · One setting for the missing sector weight

Use any four of 288–291–290–481–483–480 at the same matched stop, including waits. The calculated Level 4 follow-up uses release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the same exterior and three equal-charge colours. Use fresh copies and supply the [31-ray preparation and instruments](joint_regions.md). The initial pair rate 17/73 returns q=1/2 within that family.

Choose one of the three partitions into two pairs uniformly. Each pair independently chooses one shared basis uniformly from the four colour bases. Give equal replies −1 and unequal replies +1, then multiply the two signs **on the same trial**. The first moment of each pair detector is its odd projector P. By independence the product reads D, the average of Pᵢⱼ Pₖₗ over pairings. In the supplied mixture, conditional on each preparation type the odd rates are 0, 1/4 and 1/3 and the pairs are independent. Thus for Z=10+16q+q² and preparation weights w,

    d = ⟨D⟩ = w₂/16+w₃/9 = (2q+q²)/Z.

At q=1/2 this differs from squaring the pooled pair rate by 76/5329. An absolute error below 38/5329 on d separates those predictions at exact pair calibration.

Let b₀,b₂,b₃,b₄ be the probabilities at the four values of C₄, the sum of all six odd projectors. Let A,B,C be the symmetric, mixed and alternating probabilities averaged over the four choices of triple. The [restriction table](joint_regions.md#why-a-fourth-holder-matters) gives A=b₀+b₂/3, C=b₄/3. The identity D=Π₃/2+Π₄/3 follows by expanding the swaps or multiplying the spectral projectors Π of C₄. Hence on arbitrary inputs

    b₀=A−B/2+d,     b₂=3B/2−3d,     b₃=2(d−C),     b₄=3C.

This predicts (29,33,8,3)/73. Even exact triple lists on this preparation cannot replace the joint measurement on an unknown input. The trace-free variation Π₀/15−Π₂/15+Π₃/6 vanishes on every triple and changes d by one per unit variation.

## Why the 31 rays matter at order four

Write R for the weighted fourth moment of the chosen ray projectors. In the expansion of the prepared four-holder register, all lower ray moments are invariant under common colour rotations. The only remaining term is hR, h=w₁+w₂/16, supported on the fully symmetric sector. Write λⱼ=bⱼ/rank Πⱼ. The exact reference is

    ρ₄ = Σ λⱼ Πⱼ + h(R−Π₀/15).

In the normalized symmetric colour-count basis the fourth-root phases remove all off-diagonals except between all-equal words. For words using one, two or three different colours, the raw diagonal matrix entries of R are 13/180, 1/72, 1/180 respectively, summing the ray support weights divided by the fourth power of support size. The surviving coherences are 1/72. Multiplying by each count's number of arrangements and diagonalizing the all-equal block gives

| Symmetric subspace | Rank | R | 1095 times per-label probability at q=1/2 |
|---|---:|---:|---:|
| Equal sum of 1111, 2222, 3333 | 1 | 1/10 | 37 |
| Orthogonal combinations of these three | 2 | 7/120 | 27 |
| Counts 3+1 | 6 | 1/18 | 79/3 |
| Counts 2+2 | 3 | 1/12 | 33 |
| Counts 2+1+1 | 3 | 1/15 | 29 |

The other sectors have ranks 45,12,9 with scaled probabilities 11,10,5 respectively. All fifteen quadruples satisfy this prediction. A full common rotation average would replace all five entries of the last column by 29. It would change the preparation or the detector.

## Independent readout of the entropy slope

Resolve the complete list in the stated eigenbasis. Let Lⱼ=ln(λ₀/λⱼ) at reference, and F the mean alternating projector over triples, equal to Π₄/3. For an arbitrary trace-free direction the entropy derivative in nats is

    δH = (L₂/2) δ⟨C₄⟩ + (2L₃−3L₂) δd + (3L₄−3L₂−2L₃) δ⟨F⟩ + δ⟨J⟩.

Here J is zero off the symmetric sector. On each row of the table it equals ln(29 divided by the last column). This is the decomposition of −log ρ₄ up to an additive constant. The coefficient of δd is ln[11³/(29·10²)], about −.779. Even after a full rotation average, the variation invisible on triples above requires this fourth-order term. A term involving alternating triples alone cannot fix the one-score prescription.

On the actual preparation a second obstruction remains. Subtract the minus preparation from the plus preparation (|1111⟩ ± |2222⟩)/√2. Every triple difference and δd vanish. The entropy slope is **(2/3) ln(27/37)**, about −.210 nats. This distinction comes entirely from J.

For a local comparison let each of the four holders choose its own basis independently. For each reported ray projector X set Y=4X−I. Average Tr[J(Y₁⊗Y₂⊗Y₃⊗Y₄)] over all replies. The four-basis identity Σ Tr(Xρ)(4X−I)/4 = ρ on one colour register implies this product estimator by linearity. The [test](test_joint_four.py) sums the 12⁴ possible reports to reconstruct J and checks both directions with central entropy differences. Each score is bounded by 5⁴ ln(37/29) since Y has trace norm five. This is an exact expectation test with potentially high sampling cost. No experimental precision is claimed.

**2b · Scope.** These extra readings concern the specified local entropy register. They do not restore a Gibbs law for C₄ alone or identify the four-holder register as a proper spatial volume.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_joint_four"
~~~
