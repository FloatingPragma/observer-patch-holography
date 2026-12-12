# Which signals survive an unannounced delay?

[One remote launch with no simultaneous local pulse](age/README.md) also recovers the delay and chart fraction. The separate reciprocal survey there identifies four sending patches from rounded readings on complete Levels 1 and 2.

**On every finite closed c2 completion of the surveyed Level 202 patch, each individual face circulation has a persistent signal at observer 0's six-owner rim.** A calibration at that rim suffices. A fixed finite block of its later readings distinguishes the launch from parking, however late the block starts. Two signed trials give a disjoint patch's exact share of the whole chart. Neither trial has to identify the launch appointment.

On the complete registered Levels 1, 2 and 3 even **one private seam** at observer 0 suffices to distinguish every single-face source in a calibrated list. The general rim theorem needs no such private-seam assumption. Both results concern exact signed electric differences. They give no count of distinguishable quantum messages at finite resolution.

[Replay](read.py) · [Receipts](record.json) · [Tests](test_boundary.py) · [Scalar proof](Persistence.lean) · [Earlier loop response](../../operational_endpoint/README.md) · [Sharp journal reach](../README.md)

## Instrument and scope

The [c2 chart](../../../../SPEC.md#declared-construction) keeps the seams of observer 0's enrolled component and merges native faces across every other gateway. Its oriented boundary columns are Xᵢ, collected in C. The diagonal A contains the corner counts divided by six, with sum W. The dual graph stays connected by contraction. Thus ker C consists of constants, C1 = 0, and W counts half the number of original owners, including corners outside sharp journal reach. A face signal is a commissioned difference Xᵢ in electric flux with zero initial magnetic difference. A patch signal is the oriented sum of its face signals. This keeps the same divergence at every owner. Reversing the circulation changes its sign.

The central rim records xᵀE at each comparison, where x = Xᵢ. Its six owners compare their signed seam readings with a parked preparation and pool them with the loop orientation. A peer can check each reversed sign. At Level 202 this is the [right hexagon](../../quantum_words/survey.py) containing observer 0, address 1597151118. The left hexagon is disjoint. The [two simulated windings](../../central_capacity/README.md) deliver three flux units each, normalized here by dividing the contrast by three. The [c2 replay](../../quantum_words/README.md) propagates them on the merged chart. The earlier isolated three-hexagon experiment used a different chart. Its blind exterior does not determine reach on c2.

The experiment uses c3, one source-free comparison per recorded round, over any requested **finite** continuation. Separate readouts can use matched preparations. Equal local record counts align the participating rim readings. A compound launch prepares both contrasts before free evolution on its copy. Arbitrarily late means a bound independent of the first retained appointment, conditional on that continuation. The sealed sharp journal supplies no such ticks. No elapsed cosmic time is used.

## The late reading

Put K = C A⁻¹ Cᵀ. From a release y in the circulation subspace the [registered free step](../../../../SPEC.md#electric-seams) gives

    E₋₁ = E₀ = y,       Eₙ₊₁ = (2I − K/9) Eₙ − Eₙ₋₁.

The consecutive observations at the rim are scalar. One local launch y = x at a known appointment calibrates its visible space H, the span of x, Kx, …, of dimension d ≤ F−1 for F faces. Its scalar returns give mⱼ = xᵀKʲx by triangular substitution, or by repeating the centred filter 9(2rₙ − rₙ₋₁ − rₙ₊₁) with reflection about −1/2. Let V have columns x through Kᵈ⁻¹x. The matrices G = VᵀV and S = VᵀKV have entries mᵢ₊ⱼ and mᵢ₊ⱼ₊₁ with indices starting at zero. Stop when G is invertible and the enlarged Gram matrix through Kᵈx is singular. This proves closure by a zero squared residual. It takes 2d+1 calibration samples. K is positive definite on H, and the orthogonal projection P onto H commutes with K.

For **any** subsequent y, take 2d consecutive readings. The same centred filter, applied up to d−1 times, gives u = VᵀEₙ and v = VᵀEₙ₊₁ at the middle pair. The receiver computes

    Q(y) = 9 (u−v)ᵀ S⁻¹ G S⁻¹ (u−v) + uᵀ S⁻¹ v
         = (P y)ᵀ K⁺ (P y).

Indeed V S⁻¹ Vᵀ inverts K on H and vanishes off it. In an orthonormal eigenbasis of H each visible component with eigenvalue k contributes [9(a−b)² + k ab]/k² at successive readings a,b. The recurrence preserves the numerator. At the initial repeated pair this term is the squared launch component divided by k. [Lean](Persistence.lean) checks that invariant for every finite delay, the subsequent polarization and the scalar detection bound. The matrix and instrument arguments here are informal.

## Every disjoint patch leaves a detectable contrast

For face weights f, solve Kz = Cf. Then A⁻¹Cᵀz − f is constant. Since 1ᵀCᵀz = 0 the constant is −1ᵀAf/W. Thus for y the sum over a disjoint patch of weight b, and x the receiving rim of weight a,

    xᵀK⁺x = a(1−a/W),     xᵀK⁺y = −ab/W.

Since Px = x, the *same cross term* survives the projection, even if an entire eigenspace is invisible. Consequently

    [Q(x−y) − Q(x+y)] / (4a) = b/W,
    Q(y) ≥ (ab/W)² / [a(1−a/W)] > 0.

The first line uses two trials, with unrelated observation delays. The second follows by Cauchy–Schwarz and requires only the single remote launch. It gives a bound on the instrument itself. Write the calibrated quadratic as rᵀTr on a block r of 2d scalar readings. Every such block has a reading of magnitude at least √(Q(y)/Σ|Tᵢⱼ|). A parked trace is zero. An absolute error smaller than half the guaranteed peak separates the two when the calibration is exact. This bound applies separately to each finite chart. No practical Level 202 precision follows.

For the surveyed unit pair the predicted fraction is 1/W = 2/(20·4²⁰²) on every completion of the supplied level. The code checks the nine stored early mean comparisons against the exact local replay via [the existing receipt](../../operational_endpoint/read.py). The order-four Gram determinant is positive, so the right loop sees **at least five modes**. The prefix is too short for a full calibration by this test. The all-delay result follows from the finite argument with the verified rims. No complete Level 202 delayed trace was taken.

## What the controls resolved

* **Exact symmetric control.** With full enrollment at Level 1 only ten directions are visible to the hexagon through 0, out of 41 independent circulations. A 21-reading self calibration and 20-reading windows starting at comparisons 27, 63 and 119 for y, x+y and x−y recover all 41 remote fractions. Each pentagon gives 1/48 and each hexagon 1/40. The weakest guaranteed remote peak exceeds 2.64 × 10⁻¹⁴ in normalized units. Faces 0 and 3 give identical returns. Their difference therefore vanishes at this rim forever, since the common first ten moments determine the entire visible projection. Equal intervention on all faces is exactly zero on every seam. Individual reach gives no guarantee of simultaneous independent channels.
* **Changed weight.** An independent dual triangle changes one weight while keeping the receiver fixed. Two different late windows give the new fraction. A corrupted last calibration reading fails closure.
* **One seam.** On each registered sphere take the first incident nonbridge at observer 0. The calibration is a commissioned unit kick on that seam e with its matching endpoint charge change. Use columns Ke through Kᵈe, dropping any stationary contribution. This takes 2d+2 calibration readings and 2d+2 later readings. Here d = F−1 is the known upper bound from the complete chart. Invertibility of the two measured Gram matrices certifies that H covers every circulation. The bridge from 0 to 16 on Level 1 is completely blind.

| Registered level | Private seam | Faces distinguished | Calibration and later window, each | Highest power needed |
|---|---|---:|---:|---:|
| 1 | 0 to 3 | 27 of 27 | 54 | 1 |
| 2 | 0 to 64 | 94 of 94 | 188 | 3 |
| 3 | 0 to 256 | 395 of 395 | 790 | 5 |

For this last test the same invariant recovers yᵀKᵐy for m ≥ 0 by multiplying each visible term by kᵐ⁺¹. Equivalently use 9(u−v)ᵀRₘ(u−v) + uᵀRₘ₊₁v with R₀ = S⁻¹ and Rₘ₊₁ = Rₘ S G⁻¹. The signatures for the commissioned dictionary y = Xⱼ agree with the diagonal of CᵀC(A⁻¹CᵀC)ᵐ, determined independently at release. Their distinctness identifies the face up to reversal. The inverse response Q(Xⱼ) gives aⱼ(1−aⱼ/W). For a known unit source this returns W without a source clock.

The private-seam computation works modulo 1,000,003. Nonzero determinants and differing residues certify rank and distinction over the rationals. Agreement of residues at delay 1,003 checks implementation only. Exact recovery follows from the invariant. One test independently checks the Level 1 kick against direct magnetic and electric updates. The symmetric control uses rational arithmetic throughout.

## Physical boundary

This proves persistent sensitivity of an identified central comparison to every **separately prepared chart face**. The merge and weighting rules are declarations. A buried corner is counted in its merged face. Its owner need not be able to initiate that launch, transmit a sharp tag or store a separately recoverable bit. The proof assumes the commissioned interventions and exact free responses. It establishes neither the capacity of a physical quantum receiver nor an unlimited record program. The complete private-seam ranks are confined to the three tested enrollments.

In particular the inference to [the observed-sphere theorem](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L28-L54) still needs a proper area per corner and the identification of the same observer's causal horizon on the vacuum branch. The electric fraction alone is invariant under changing the proposed proper-area conversion. This experiment resolves a reach question and leaves that geometric identification open.

From the RER root, using the research Python environment and the Lean checkout, run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/reachable/boundary
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.reachable.boundary.read | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Persistence.lean")
~~~

The receipt pins release 20261203-electric-seams-v1, seed 2026120113, the complete archive manifest and both Level 202 manifests. These are simulated follow-ups to the named surveys.
