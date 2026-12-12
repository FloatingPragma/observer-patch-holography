# From the distant comparison to a minimum occupied fraction

**At least 22.60% of the successful phase-corrected preparations must have a nonempty reading in the selected pair of field modes.** This is a prediction for a calibrated joint vacuum test on fresh copies. Observers 52 and 56 supply the squared electric readings, compared with the retained reference at the [scheduled waits](../README.md). No counter reading or upper limit on the number of quanta enters this implication.

Use the [witness definition and error assumptions](../PROOF.md#what-rules-out-a-replacement) and the detector D exactly as stored in [electric.json](../electric.json). Its entries are integer pairs divided by 10¹¹. Let dᵢ be its column i. Let aᵢ denote the canonical annihilator for the i-th calibrated free line and cᵢ its real receiver weight. Define

    bᵣ = Σᵢ conjugate(Dᵣᵢ) cᵢ aᵢ,      r = 1,2.

The target is their two-dimensional mode span. Orthogonalize the modes before testing for vacuum. The Gram matrix of commutators [bᵣ,bₛ†] has eigenvalues a ≥ b. The numerical premise needed **in addition to the witness** is

    0.08568 ≤ a ≤ 0.08569,      0.06430 ≤ b ≤ 0.06431.

This premise concerns the calibrated line weights. The [minor check](minors.py) uses these boxes and does not determine them from D alone. The span is defined at release. At later waits use the corresponding freely propagated span. The comparison uses matched copies of one ensemble and the specified free rotation. The original material positions and the occupation of an individual seam are different observables.

## Keep the diagonal cost

Write a purification as Σᵣ |r⟩ψᵣ in the reference basis. All operators below act trivially on any unused purifying space. Put xᵣᵢ = cᵢaᵢψᵣ and let xᵢ be its two-entry column. Use reference index first and define

    J = I₂ ⊗ conjugate(D),    y = Jx,    yᵣₛ = bₛψᵣ,
    h = (1,0,0,1)ᵀ,          Fψ = h†y = b₁ψ₁ + b₂ψ₂.

The weighted trace L is Σᵢ ‖xᵢ‖². The full overlap in the witness is ‖Fψ‖². Its unmeasured diagonal contributes Σᵢ ‖dᵢ†xᵢ‖². Removing this diagonal as in the receiver therefore gives the exact relation

    W = ‖Fψ‖² − ⟨x,Hx⟩,
    H acts on each column i by Hᵢ = I₂ + dᵢdᵢ†.

No individual diagonal reading is required. For γ = 58/625, the following is a four-dimensional check.

    M = J H⁻¹ J†
      = Σᵢ (I₂ − dᵢdᵢ†/(1 + ‖dᵢ‖²)) ⊗ (conjugate(dᵢ) dᵢᵀ)
      ≤ (I₄ + γ hh†)⁻¹ = I₄ − γ hh†/(1 + 2γ).

[Exact complex rational arithmetic](minors.py) verifies that the slack is Hermitian. The four leading principal minors rounded down in units of 10⁻¹⁵ are 46257994202601, 1132672025019, 453052 and 61. Each is positive, so Sylvester's criterion proves the inequality. D enters with its stored phases and rounding.

Multiplying by the square root of I₄ + γ hh† on both sides proves that (I₄ + γ hh†)¹ᐟ² J H⁻¹ᐟ² is a contraction. Applying it to H¹ᐟ²x gives

    ⟨x,Hx⟩ ≥ ‖y‖² + γ ‖Fψ‖²,
    W ≤ (1−γ) ‖Fψ‖² − Σᵣₛ ‖bₛψᵣ‖².

This step keeps the cost of any interference with the other 24 lines without assuming they are empty.

## Bound every occupation

Rotate the two b operators unitarily to √a u and √b v with u,v canonical orthogonal annihilators. Rotate the reference components by the complex conjugate unitary. This preserves Fψ, the summed norms and the target vacuum projector.

For each possible output of F with i quanta in u and j in v, there are two input vectors, reference 1 with occupations (i+1,j), and reference 2 with (i,j+1). The right side above on that block has matrix

    [ −γa(i+1)−bj                  (1−γ)√(ab(i+1)(j+1)) ]
    [ (1−γ)√(ab(i+1)(j+1))         −γb(j+1)−ai          ].

Remaining inputs with no quantum in the mode their reference selects have only a nonpositive contribution. On the target vacuum the expression is zero. Other modes and any untouched reference systems are spectators.

Set β = 151/2500. Subtract this block from βI₂. The diagonal is positive. Its determinant expands as

    C + ai U + bj V + γ a² i(i−1) + γ b² j(j−1) + 2γab ij,
    C = β² + βγ(a+b) + (2γ−1)ab,
    U = β(1+γ) + 2γa + (2γ−1)b,
    V = β(1+γ) + 2γb + (2γ−1)a.

Each coefficient C, U, V is affine in either eigenvalue separately. Checking all four corners of the stated rectangle gives minima 6215349/6250000000000, 1845829/62500000 and 509579/62500000 respectively. All other terms are nonnegative for **integer** i,j ≥ 0. Thus the upper bound holds on every number sector. Finite weighted second moments suffice to sum the quadratic forms. No truncation enters.

Let p be the probability of at least one quantum in the target span. Summing gives W ≤ 0.0604 p. The [receiver lower bound](../verdict.json) 0.0136545 implies p ≥ 0.22606788. Even the weaker strict bound W > 0.013654 suffices for p > 0.226. A recorded source position gives no positive witness in this test. This inference neither counts exactly one quantum nor identifies the carrier as a freely moving material stock.

Run the two rational checks directly with SymPy.

~~~sh
python3 -B minors.py
~~~
