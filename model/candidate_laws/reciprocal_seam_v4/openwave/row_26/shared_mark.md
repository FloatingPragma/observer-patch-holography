# Which energy does a shared mark measure?

**Two receivers agree on a three-valued answer. Its entropy responds to the squared difference from a reference field.** Squaring each total field first gives a different answer. The [direct Q test](q_release.md) removes the need to translate two private readings into a prepared signal.

[Tables](shared_mark.json) · [Replay](shared_mark.py) · [Tests](test_shared_mark.py) · [Entropy derivative](SurfaceBalance.lean) · [Independent field energy](../row_19/wave_norm.md)

## 2a · A controlled source with all branches kept

Use the [same registered rim and launch clocks](surface_metric.md), Level 202 r3000, shot zero, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. On two fresh auxiliary copies put a double at A, a vacancy at G and X, and positives at Y,K,B. The six oriented fluxes around A–G–X–Y–K–B–A are (−3,−3,−3,−2,−1,0). G and A make a strict write. Summing over both stocks gives probability ½ for either private collar bit at G. This uses the [registered comparison](../../SPEC.md#three-terminal-comparisons).

Supply private access, independent copies and a controller that chooses the matched circulation m = first bit minus second bit. This last operation is a preparation choice. The selected m sets no detector answer. The [three launches](face_derivative.md) independently give

    m = −81 E_GX(2) − 143 = 243 b_BK(3) − 1949.

Here b is the integrated magnetic answer across the KB rim. Absolute errors below 1/162 on E and 1/486 on b suffice to identify m. There are two unresolved records behind zero, one behind each sign. At this reference the entropy of the signed reading is 3 ln(2)/2 and the extra information available in the two private records conditional on the sign is ln(2)/2.

Vary the three probabilities by (u,−u−v,v) per unit parameter while retaining the equal split given zero. This requires a varied preparation. Biasing independent fair bits alone gives zero first variation of the nonzero probability. A symmetric nonzero direction can instead vary their correlation while keeping the marginals fair. At the reference,

    δH(m) = (u+v) ln 2 = −δH(private pair | m)
          = 59049 ln(2) δ⟨(b−1949/243)²⟩.

This is the unique quadratic calibration in b up to a constant on all three answers. Raw power minus reference power has the additional term 3898m/59049. A transfer between the two signs detects it with no entropy change. The [conserved field comparison](../row_19/wave_norm.md) gives U = 284χ m² for the whole difference wave. Thus δH = ln(2) δ⟨U⟩/(284χ) on this menu. Extra unseen circulation defeats this calibration. The operational split alone supplies no physical area.

## How far does the energy calibration extend?

Give each side n independent bits and send the difference of their sums. Counting a zero on the second side as one makes n+m the total of 2n fair bits. Hence the multiplicity is dₘ = binomial(2n,n+m). The information balance holds at every n because the joint distribution over all fine records is uniform. At n=2 the multiplicities are 1,4,6,4,1. The modular cost at |m|=2 is ln 6, different from four times the cost ln(6/4) at |m|=1. An exact universal quadratic weight fails there.

There is a controlled limit. With U₁ = 284χ, the mean difference energy at the reference is nU₁/2. For 1 ≤ |m| ≤ M ≤ n put z = (2M−1)/(2n+1). Then

    2n/(2n+1) ≤ ln(d₀/dₘ) / [Uₘ/(2⟨U⟩)] ≤ 2n/(2n+1) [1 + z²/(3(1−z²))].

Indeed the log ratio sums ln((1+x)/(1−x)) at x=(2j−1)/(2n+1), j from 1 to |m|. Integrating 2/(1−t²) from 0 to x bounds each excess over 2x between zero and 2x³/[3(1−z²)]. The leading sum is m²/(n+½). The response and the energy scale as m and m² by the linear difference update with identical source jumps. The tests check all count ratios in four windows and replay both signs at their endpoints.

At n=4096, M=64 the relative discrepancy per sector is below .000123. A signed entropy variation has absolute error bounded by that factor times Σ |δpₘ| Uₘ/(2⟨U⟩) for variations supported in the window. This does not control relative errors after cancellations or tails outside the window. The copies, supplied controller and continuing appointments are resources. The construction derives no vacuum distribution, gravitational coupling or clock unit.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.shared_mark` from the repository root.
