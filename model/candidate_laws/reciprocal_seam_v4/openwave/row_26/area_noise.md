# What is lost by counting the modes separately?

**A survey with bounded reference variance cannot supply the required area change through one increasingly fine count record alone.** Its reference standard deviation in area-entropy units would have to grow as 0.553 times 2^(j/2) at refinement j. Even a single coherent mode can retain more information about the beam than all the separate counts. This identifies an instrument to test before attempting an area calibration.

[Count comparison](area_counts.md) · [Beam](null_beam.md) · [Earlier Maxwell bound](area_covariance.md) · [Values](area_noise.json) · [Calculation](area_noise.py) · [Checks](test_area_noise.py)

## 2a · One trial at the reference

Use the same untagged scalar preparations and three frames as the beam experiment on the calibration of Level 202 group 4077605815. C counts the scalar and all three gradient channels in the [nested bins](current_ball.md#a-finite-word-c-can-count), with their final overflow answers. D can see any function of the **whole joint word**. This calculation uses the effective thermal modes, supplied before counting. The v4 terminal signs calibrate a drive, with no physical number counter or area survey established.

Divide all signed first derivatives by R⁴λ², common within each frame. Align one gradient with the beam. For a bin let b be the integral of H², H²=4π²x/sinh²(πx), and brackets denote H²-weighted means. The scalar and longitudinal mean occupation changes before clipping are

    s=b [⟨x⟩²+(2⟨x²⟩−1)/3],       g=b ⟨√(1+x²)⟩²/3.

The other two changes vanish. In a rotated frame g divides with weights given by squared direction cosines. This can only lower the information calculated below.

At the reference the mode counts are independent and geometric with means N=⟨n⟩, n(x)=1/(exp(2πx)−1). Let q=N/(1+N). For count k below overflow M, the log probability derivative per unit increase in N is U=(k−N)/[N(1+N)]. At overflow it is M/[N(1+N)] from the tail qᴹ. The unreported common sign and template can correlate different channels. At first order the product of their conditional number laws differentiates one factor at a time. Thus the signed probability derivative divided by the reference probability is

    L = Σ_bins (s U_scalar + g U_longitudinal).

This score is centred. Overflow hides a geometric excess with conditional variance N(1+N) by memorylessness. Consequently the normalized Fisher information of the word in this direction is

    Iⱼ = E₀ L² = Σ_bins (s²+g²) (1−qᴹ)/[N(1+N)].

This uses a derivative at zero at each fixed refinement. The [two-sided construction](thermal_curve.md) has the same derivative for each finite word. The result also applies to the difference of the two original right derivatives.

## 2b · What would rule out a proposed survey?

Let Z be the signed area reading in nats, for example η times a calibrated proper area at fixed volume. Require that the mean of Z conditional on the word has **zero net first variation**, including any shift in calibration, cut or detector. Then its normalized mean change is Cov₀(Z,L). If an independent test instead bounds the omitted change by u, the magnitude is at most

    SD₀(Z) √Iⱼ + u.

This follows by differentiating the conditional expectation sum as in the [survey comparison](area_covariance.md#2b--the-boundary-experiment), then applying Cauchy–Schwarz. A residual allowance e on a required entropy slope h reduces the necessary standard deviation to at least max(0,h−u−e)/√Iⱼ. The mathematical bound is sharp at fixed j for unrestricted signed lookup tables, by using Z=−hL/Iⱼ. Defining a geometric reading that way would put the target into its calibration.

| j | Bins per channel | Iⱼ | Minimum SD for clipped entropy | Minimum SD for full regional slope |
|---:|---:|---:|---:|---:|
| 4 | 112 | 5.592955 | 2.22208 | 2.22576 |
| 6 | 704 | 1.414668 | 4.42529 | 4.42559 |
| 8 | 3,840 | .353927 | 8.84790 | 8.84793 |
| 9 | 8,704 | .176970 | 12.51262 | 12.51263 |

The table sets e=u=0. It uses the [count entropy slope](area_counts.md) or the full 8π²/15. Both tend to the same positive number. The standard deviation is across **single reference trials**, distinct from sampling error of an estimated mean. With m independent words per output replace Iⱼ by mIⱼ. A survey with bounded reference variance and fixed m fails in the limit if the gap h−u−e stays strictly above a fixed positive margin. Even a loss of 3.60157071 nats per additional count would then be unavailable. A changing conditional response, growing fluctuations, more copies or coherent readout can evade this obstruction. No physical area value is assumed.

## Why the loss persists at high and low frequencies

Write ε=2⁻ʲ. Each bin has width ε d(x) where d=1 above frequency one and d is the lower endpoint of the dyadic octave below one. Give each bin's contribution to Iⱼ/ε a density constant on the bin, zero outside the coverage. At every fixed x>0 away from endpoints it tends to

    (16π²/9) x H² d(x) [(5x²−1)²+(1+x²)²].

Indeed the local means tend to point values, qᴹ≤exp(−3j), and H²/[n(1+n)]=16π²x. For domination use convexity of 1/[n(1+n)] in n>0. In each bin B,

    b²/[N(1+N)] ≤ b ∫_B 16π²x dx.

The largest frequency in B is at most twice any frequency x in the bin. H² decreases, so b/width ≤ H²(x/2). Thus the density is bounded by

    (32π²/9) x H²(x/2) [(1+20x²)²+(1+4x²)²].

This is integrable even at zero. Dominated convergence gives **Iⱼ/ε → 90.60972…** by numerical evaluation of the limiting integral. Omitting overflow gives the same limit. The checks integrate the same expression independently by subtracting dyadic corrections from the exact d=1 integral. The sharp asymptotic SD coefficient is (8π²/15)/√90.60972… ≈ .5529821 for the aligned instrument.

## A control available before counting

On a fresh copy use the [longitudinal band](null_beam.md#one-yes-or-no-setting-on-three-ensembles) [1/4,1]. It lies in the span of a group of fine modes. Combine their amplitudes with weights √(bᵢ/Σ bᵢ) before asking whether the oscillator is empty. The reference probability p is .90180790, its normalized derivative is −.82744516, and its binary information is **7.73193**. Even all *unclipped* counts at j=4 carry only 5.59296. No fixed classical processing of that word can reproduce this probability and its slope, by the same variance inequality applied to the binary answer.

Reverse the relative phase of the subband [1/2,1] by π before recombination. This keeps the reference probability and each separate number distribution unchanged. The recombined derivative falls in magnitude to .13506608. This tests phase sensitivity independently of the proposed geometry. Identifying a proper survey on the same preparation and controlling its conditional response remain open.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.area_noise` and test `test_area_noise.py` from the repository root.
