# Can the exchange counts supply the missing edge entropy?

**One edge size per recorded price cannot reproduce the proposed enclosing-ball response.** This includes all 30,240 assignments bounded by the number of available words in each bin, allowing independent positive gains at the two appointments. The conclusion concerns that specific instrument and the uniform reference on the six holders.

[Exact enumeration](edge_counts.py) · [Surviving assignments](edge_counts.json) · [Direct checks](test_edge_counts.py) · [Measured probabilities](regional_null.md)

## 2a · One finite first-law test

Use the [registered six holders and two stops](regional_null.md) of entry 1235, Level 202 r13952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The simulated observations count odd exchanges on B at release and on A one continuing write later, using fresh copies. Both counts include zero. At the uniform reference the numbers of possibilities m in the bins are (10,8,2) on B and (7,9,3,1) on A.

The [finite bulk and edge first law](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L114-L136) requires identifying the bulk pairing and the central contribution. Test a specific regional entropy consisting of the Shannon entropy of the count plus the mean log dimension of a maximally mixed edge at that count. Its first variation scores bin i by ln(dᵢ/mᵢ), dropping a constant. If the edge is a tensor factor of the whole bin, dᵢ divides mᵢ. We even allow arbitrary integer 1≤dᵢ≤mᵢ. Use one fixed assignment on each cut and combine their slopes with positive weights wₐ,wᵦ.

For the **separate** proposal to recover bulk by subtracting a putative edge directly from count entropy, the score is −ln(mᵢdᵢ). The complement U leaves B fixed. To cancel its A changes (1,−3,3,−1) would require 7d₀d₂³=27d₁³. The exponent of seven on the left is one or two modulo three, impossible on the right. This tests the subtraction proposal alone.

## 2b · The measured changes fix the allowable ratios

For a response entirely determined by the [local exchange profile](profile_area.md), both changes U and V₀ in the [price records](regional_null.md) must cancel. In the additive test U forces the four A ratios dᵢ/mᵢ to be (1,r,r,1) for r=1/3, 2/3 or 1. Write x,y,z for the three B ratios, L=ln(y/x) and K=ln(xz/y²). The V₀ condition is

    wₐ ln r + wᵦ K = 0 .

At r=1 only constant scores survive. Otherwise K>0. Write Aᵢ,Bᵢ for changes in count probabilities, c,b for the 34 and 23 odd changes. On the full four-dimensional matched family the integer products give

    A₁ + A₂ − B₂ = −4c + 19b/8,      B₁ + 2B₂ = 2b .

Hence the combined response is wᵦ[K(4c−19b/8)+2Lb]. F has (c,b)=(C,0), R has (0,C/2). The ratio of R response to F response is

    R/F = −19/64 + L/(4K).

* **Tensor factors.** The 32 possible B assignments satisfy (y/x) exp(−2K) ≤ 125/128 whenever K>0. Thus R/F < 13/64, below the required 1/2 even for arbitrary nonnegative spatial weights.
* **All bounded dimensions.** Requiring R/F≥1/2 leaves only the pairs (y/x,exp K)=(5/4,16/15) or (25/16,128/125). They give about .56751 and 4.40751. For the [specified squares and enclosing radii](profile_area.md), t>7 requires **17/20 < R/F ≤ 1** at both centres and their reversals. Neither fits. The comparisons use exact integer powers, including 80L≥367K and 16L≤83K for the closed interval.

**Unequal steps.** Let Dᵢⱼ be the squared separation and take t strictly larger than every D among sites 2…5. About centre j the measured profile predicts R/F = 1/2 + (2t−Dⱼ₂−Dⱼ₅)/[2(2t−Dⱼ₃−Dⱼ₄)]. If D₂₃ and D₄₅ are at most t/2, both sums of weights exceed t/2 and are at most 2t. This gives 5/8 < R/F < 5/2, still excluding both candidates. For all eighteen [transported field calibrations](../row_27/guide_scale.md) at all four centres, the tests give the narrower enclosing interval [5/7,13/10]. Increasing t moves the ratio toward 1.

**Control on scope.** At equal weights only constant scores cancel both hidden changes. With dimensions (7,3,1,1) on A and (3,3,1) on B and wₐ/wᵦ=ln(16/15)/ln 3, the first nonconstant ratio passes the weaker positivity test. The B dimensions need not divide their bins in this example. Allowing different mixtures, resolving further records, including variable within-bin entropy or adding independent edge degrees of freedom changes the question. No result here excludes a physical ball reconstructed by such means.

The [fixed-volume test](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L86-L132) still needs independent volume and area variations. The coefficient from one ordinary volume-matched experiment must predict the other transfers. A coefficient chosen to fit gravity would leave the strength clause open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.edge_counts` from RER.
