# Which depth can one home read?

**A receiver can distinguish three depths without seeing the source
setting.** Four preparations also require three independent coordinates
after normalization in the calibrated two-mode description. They do
not determine where four physical events occurred.

[Delivery experiment](README.md) · [Two-mode signs](../../row_26/neutral_collision.md)
· [Four preparations](../../row_27/range_dimension.md) ·
[Proposed clock comparison](../../row_27/clock_transfer.md)

## 2a · Recover the launch comparison

Use the same six homes, preparations and two fields as in the
[delivery test](README.md). This follow-up adds preparation checks to
the [original forecast](PLAN.md) using a separate random stream. On
fresh copies at launch use the three odd rates and the signed ordered
comparison of the neutral slots. Convert these four means to

    (a,b,x,y) = (K₁₁, K₂₂, Re K₁₂, Im K₁₂),     K = Q†ρQ.

Give the sign readings of the nine pilots to each receiver. Infer
the four test readings from that receiver's 64 charge contrasts alone.
Compare with the direct signs afterwards. In addition to the ten
launches of the forecast use the reference centre, the positive
diagonal shift (called direction here) and the phase preparation
from the [two-triple experiment](../../row_26/response_ranges.md).
All 52 four-component intervals agree with the direct sign comparisons.

When b and the determinant are resolved positive, take

    z=(x+iy)/b,     h=√(ab−x²−y²)/b.

The two components of z and the depth h specify K up to scale.
Conversely K/b has entries |z|²+h², z, z* and 1 in row order.
The depth is the part of the first response left after projecting
out its common component with the second, expressed as a ratio
of amplitudes. Both transverse entries can vanish while h varies.

For the depth tests supply K=w diag(h²,1)/(1+h²) with the remaining
weight on the uniform placement, w=⅓ or ⅔. Bound the determinant
using the extreme diagonal products and squared off-diagonals over
the four intervals. Divide the square root by the opposite endpoints
of b. The following envelopes contain both fields and both receivers.

| w | h=½ | h=1 | h=2 |
|---|---|---|---|
| ⅓ | [.48,.52] | [.96,1.04] | [1.85,2.16] |
| ⅔ | [.49,.51] | [.98,1.02] | [1.92,2.08] |

Stack the four predicted rows for direction, phase, twinA and twinB.
Subtract the Frobenius norm of the component error bounds from the
smallest singular value. The lower bound exceeds .061 on each panel.
The matrices are independent. Dividing by each positive trace makes
them affinely independent in the three-dimensional trace-one plane.
This excludes a two-parameter affine fit there. It leaves the spatial
interpretation and the choice of a distance rule open. For example
at z=0 the distances to h=1 from ½ and 2 are ½ and 1 in the filter
chart, and ln 2 for both in the normalized collision comparison.

## 1 · How much can a single signal establish?

The proposed [two-clock test](../../row_27/clock_transfer.md) compares
centre C=I/3 and twinA T at collision separation ln 2. Suppose the
only difference available to the receiver is this preparation, with
identical apparatus, ancillary inputs and control rule. Pull any final
decision back to a launch effect F between zero and the identity.
This includes adaptive observations and the refusal branch.

T has eigenvalues .8, .2 and 0, so T ≤ 2.4 C. Any event with probability
p on T has probability at least p/2.4 on C. No such event can identify
T without false positives. Even on n independent copies the bound
holds with 2.4ⁿ. For a compulsory one-copy decision with equal priors,
success is (1+tr F(T−C))/2. The positive eigenvalue of T−C is 7/15,
so the error is at least 4/15. Projecting on that eigenvector attains
the bound among unrestricted effects. An independent tag or a different
source changes the hypothesis.

For a concrete repeated comparison choose count ten after inspecting
the nominal responses. At this stop put the threshold halfway between
the two measured send-minus-park contrasts. The gap to the threshold,
after subtracting 2ε for calibration, exceeds .0014 for each setting,
field and receiver. Home 3 reads a higher contrast on T, home 5 on C.
On five million fresh independent copies per arm at the same setting,
the one-sided probability of crossing that threshold in error is at
most exp(−5,000,000 × .0014²) < .000056 given the calibration bounds.
This follows by summing the squared ranges of the two sample means,
2/5,000,000. It is a forecast for repeated preparations. There are no
individual arrival times in that comparison.

## How the count bounds are calculated

Use 2⁴⁸ synthetic binary trials per marginal, drawn as binomial totals
with seed 4077605815. The extra stream uses (seed, |f|, 1). The replay
contains 18,382 marginals. Allow 65,536 in the union bound. Under
independent trials within each marginal the simultaneous sampling
bound at family risk .01, plus a numerical allowance, is

    ε = √[log(2 × 65536/.01)/(2 × 2⁴⁸)] + 10⁻¹⁰ < 1.71 × 10⁻⁷.

The numerical allowance assumes the nominal calculation is accurate
to that tolerance. No field, phase or timing drift is included.
The sample size specifies a precision budget for this simulation.
The script draws totals directly.

For each launch ρ expand its matrix in the nine pilot projectors.
The pair coefficients are twice the real and signed imaginary parts
of the off-diagonals. Their absolute sum is at most 2√2 because
|ρᵢⱼ| ≤ (ρᵢᵢ+ρⱼⱼ)/2 and there are three slots. Correcting the diagonals
costs at most the same sum in addition to the original trace one.
Thus the coefficient vector c satisfies ‖c‖₁ ≤ C₀=1+4√2.

Let Y be the measured 64 by 9 table and v the measured test column.
Each contrast costs 2ε. Linearity gives ‖v−Yc‖∞ ≤ t=2ε(1+C₀).
The table error in operator norm is at most 2ε√(64 × 9). Require
the smallest singular value to exceed this and check the computed
left inverse L. With R=I−YL reject any history for which a row i has

    |(Rv)ᵢ| > t ‖Rᵢ‖₁ + C₀ ‖(RY)ᵢ‖∞ + 10⁻¹⁰.

For any measured pilot row u with per-entry allowance e set b=uL.
Predict bv. Write its error as a sum of the test residual, the
computed inverse residual and the pilot errors. The resulting radius is

    t ‖b‖₁ + C₀ (‖u−bY‖∞ + e) + 10⁻¹⁰.

Use e=ε for admissions, twice ε times the sum of meter weights for q,
and 2ε for terminal contrasts. For the four sign coordinates multiply
ε respectively by 1, 5/3, 2/√3 and 2/√3 using the sign formulas.
For q/p take all four endpoint ratios and require positive lower p.
This uses the pilot counts for calibration. The test intervals contain
no fit to the later readings.
