# From recoil to a two-charge price on the same guide

**The measured change in relative pitch predicts a one-radian action difference over three cells.** No applied spatial pulse enters this comparison. Trying to read the same recoil as one spatial momentum transfer on the signed survey fails a held test. The guide folds back across that chart.

[Records](folded_price.json) · [Calculation](folded_price.py) · [Checks](test_folded_price.py) · [Two released charges](pair_kick.md) · [Applied spatial probes](spatial_vertex.md)

## 2a · What remains after cancelling single-holder prices?

Use the [Level 4 preparation](pair_kick.md#2a--two-counts-of-the-same-release), seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Cells 0 through 5 are

    (2967,2964) (2996,2984) (3028,3031) (3030,2985) (2990,2991) (2989,2986).

The links and survey inputs are archived. The preparations and detectors are supplied for calculated follow-ups with the matching electric writes and the same compensated exterior. Each holder records one continuing count A from release. Both lowers can move. A compares within cells, so distinct occupied cell sets cannot mix.

Take the first [wave launch](pair_kick.json) at bias zero. From the four terminal rates on each side reconstruct the two translated amplitude ratios at release and after A. The left and right pitch changes are −1/6 and +1/6 radian per cell. Subtract left from right to get w=1/3. A common momentum origin drops out.

On fresh copies put the lowers in cells i,j, both at the first home of their cell. Repeat using both second homes. Write Pᵢⱼ for the mean initial active action in radians. The sharp-copy readout sums the electric squares divided by 108 and the exchange prices g(1−⟨swap⟩) on A, g=π/4. This is [active work divided by six](../../dynamics.py). For i<j<k<l measure

    W = Pᵢⱼ + Pₖₗ − Pᵢₗ − Pⱼₖ,     Z = Pᵢₖ + Pⱼₗ − Pᵢₗ − Pⱼₖ.

Both cancel arbitrary contributions uᵢ+uⱼ, including separate offsets at every home. With flux b between the lowers and b±3 outside, moving right by one home adds (3+2b)/36 for the left lower and (−3+2b)/36 for the right. Exchange adds the same 2g on each sharp placement. Thus the difference of the two **cell** increments equals w, and

    W = (k−j)w,     Z = 0.

Independently read W and Z by interference. Launch the normalized sum of placements ij and il. For their terminal amplitudes a,c compare |a|², |c|², |a−c|²/2 and |a+i c|²/2, counting all attempts. Subtract the last two rates from the mean of the first two for real and imaginary parts of a* c. The four within-cell configurations have the same generator on every such occupied cell set up to the scalar P. Thus the two return factors after removing exp(−iP) are identical. Adding the argument from kl versus jk gives W modulo 2π. Use ik versus jk and jl versus il for Z. Sharp-copy readings select the branch and check the inference independently.

| Cells | Measured W at b=0 and 1, both home choices | Changed link, b=0 first homes |
| --- | ---: | ---: |
| 0125 | 1/3 | 1/3 |
| 0235 | 1/3 | 1/3 |
| 0345 | 1/3 | 5/12 |
| 0134 | 2/3 | 2/3 |
| 0145 | 1 | 13/12 |

All residuals including Z are below 10⁻¹⁰ radian. The result at 0145 is predicted both by the wave experiment and by adding 0134 and 0345. The separate sensitivity control adds the square of the field between homes 2985 and 2990 divided by 216 to the generator. That link cannot exchange on A. Its second difference in the three flux readings is 18/216. Thus just the comparisons spanning this internal cut gain 1/12 radian. Additivity survives but the short and long estimates W/[36(k−j)] now differ. With unchanged v4 they all give 1/108. A localized change can imitate a scale effect.

## 2b · Does the measured transfer have one spatial wave vector?

Independently reconstruct the [signed survey](../row_26/slab.md) on the 5,113 reachable holders. Use its positions rounded to seven decimals. Test whether one vector K accounts for the relative pitch changes as a linear phase K·X on both choices of home. Use the short branch, with no hidden whole turns. For each home choice take the three successive position differences between cells 1 through 4. At these steps W with the outer cells 0 and 5 measures the gradient of the action with the other lower on the right minus that with the other lower on the left.

Fitting K to the three first-home steps gives **.194501, .017225 and .483035** on the second homes. Each measured value is 1/3. Even refitting all six steps cannot bring every error below .06 radian. The stacked matrix M has least singular value above .0335 and least Euclidean residual above .2009. Moving each home by at most .0002 changes M by at most .0004√6 in norm. A fit within .06 per entry would require |K|≤√6(1/3+.06)/(.0335−.0004√6)<30, contradicting .2009>√6(.06+.0004·30).

There is a separate test of any price uᵢ+uⱼ+V(distance) with a common monotone V. At 0134 the survey gives d₀₁<d₀₄ and d₃₄<d₁₃. A nondecreasing price requires W≤0. At 0345 it gives d₀₃>d₀₅ and d₄₅>d₃₄. A nonincreasing price requires W≤0. Both observations are positive. The orders persist at any common fractional position t along each cell. Each larger minus smaller squared distance is a quadratic in (1−t,t) with every matrix entry above 2.13. Distances stay below five, giving a margin above .213. Even a monotone regraduation of the ruler cannot remove this conflict.

**Resolution and scope.** Each complex fringe has error ≤2√2 times the absolute rate error. With magnitudes above .125 here and .0015 on the wave, errors of 10⁻⁴ and 10⁻⁶ respectively give angle errors below .0046 for W and .0076 for w, including both wave stops. These are sufficient tolerances with exact preparation and phase calibration. No finite sample precision is claimed. The radial exclusion applies to the sharp active action. Inferring it from fringes alone under a different dynamics would require rechecking the return factors.

These records identify an additive interaction along the released path. A different spacetime reconstruction, a position-dependent impulse or additional path dependence remains possible. Neither a physical momentum unit for recoil nor a threshold tied to a lightest charged mass follows. The same caution applies to using this initial active work as an asymptotic separation energy in rows 13–15.
