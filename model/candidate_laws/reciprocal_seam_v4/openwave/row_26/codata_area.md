# How small a fixed-volume response would match ordinary gravity?

**A reduced Compton ruler lets observers compare a dimensionless strength
without assigning seconds to writes.** The proposed 16 ranges would still
need a physical calibration. The simulated source counts below resolve
one entropy contrast. They supply no geodesic change.

[Calculation](codata_area.py) · [Benchmarks and uncertainties](codata_area.json) ·
[Checks](test_codata_area.py) · [NIST 2022 CODATA values](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)

## 2b · Infer first, compare separately

Calibrate a fixed length λ = ℏ/(mc) independently of gravity on the
same range instrument. Take entropy in nats. At fixed proper volume assume
stationarity δS + η δA = 0 and the physical identification
η = 1/(4ℓ_P²), where ℓ_P² = ℏ G_N/c³. Then

    −δ(A/λ²)/δS = 4 α_G,      α_G = G_N m²/(ℏ c).

For the [16 chords on 12356XY](survey_rank.md), the reference Gram
determinant is g = (1+1/√5)²(1−2/√5) ≈ .22111456. In that small-ball
regime use their weighted squared-range slope T, in units λ².
The leading area slope is 4πT/(5g) in the same units. **Estimate**

    α̂_G = −πT/(5g δS).

This takes neither G_N nor a fitted normalization as input. Zero T at
nonzero δS returns zero. With δS=0 there is no strength estimate.
Use an independently measured fine-structure constant α for the
gravity-to-electric force magnitude ratio α̂_G/α for two identical masses
of unit charge in the static point limit. The following external targets
use G_N **only for comparison**.

| Ruler | α_G | α_G / α | Area loss in λ² per nat |
|---|---:|---:|---:|
| Electron | 1.75181·10⁻⁴⁵ | 2.40061·10⁻⁴³ | 7.00724·10⁻⁴⁵ |
| Proton | 5.90615·10⁻³⁹ | 8.09355·10⁻³⁷ | 2.36246·10⁻³⁸ |

Use the NIST values for G_N, electron mass, proton/electron mass ratio
and α. The receipt varies all four by ± one quoted standard uncertainty,
using the adverse endpoints. Each relative change is below 2.25·10⁻⁵
for these targets. This is a sensitivity box with no joint coverage
claim. The SI values of h, c and elementary charge are exact. The two
columns of mass-dependent predictions scale by the squared mass ratio.
Converting the same slopes into two units gives no independent second
test. Assigning a Planck time to a write would already import G_N through
t_P² = ℏG_N/c⁵. A freely chosen length conversion could likewise fit any
positive strength.

## 2a · A source contrast and the required resolution

Use the [crossing counts](crossing_bit.json) on the supplied stationary
F and R pairs of [entry 1235](charge_profile.md), Level 202 r13952,
release `20261203-electric-seams-v1`, seed 2026120202, shot zero, manifest
SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Holders 1370901768 and 1370899716 report odd or independently kept
equal at 23 just before B. From high minus low in yes frequency use
δS = ln(19/11) δp, the linear entropy change about the fixed 11/30
blank. For each pair the calibrated δp=1/6144 gives 8.89557·10⁻⁵ nats.
The simulated samples give 8.96908·10⁻⁵ on F and 9.23437·10⁻⁵ on R,
each within a simultaneous 99% counting allowance of 1.32·10⁻⁵ nats.
This is the [binary register](crossing_bit.md). Resolving all four
outcomes gives opposite entropy signs on F and R. A physical argument
has to select the register.

On separate matched copies the binary hypothesis predicts the same
negative T on both preparations. Hold R out. At the nominal source
and external strength, |T| is 5.48401·10⁻⁵⁰ in electron units or
1.84891·10⁻⁴³ in proton units. If each squared-range **slope** has
absolute error ε, the worst-case error on T is at most 25.84ε.
With all other errors zero a nominal reading excludes zero for
ε < |T|/25.84. That scale is 2.1223·10⁻⁵¹ or 7.1552·10⁻⁴⁵ in
the respective λ² units, both **3.165·10⁻⁷⁶ m²** per scaled slope.
Using the lower count endpoints and the lower strength box instead
reduces the two scales to 1.825·10⁻⁵¹ and 6.153·10⁻⁴⁵.
For disjoint equal-error bands about zero and target halve these
scales. Matching CODATA precision would require relative control of
the entire inference near 2.25·10⁻⁵, including a much tighter source
estimate if using counts.

These are conditional error budgets. Include independent errors from
the ruler, entropy calibration, stationarity and geometric remainders.
The [fixed colour ruler](colour_range.md) has no such measured physical
response. Neither a mass tag nor a common rest ball, area law or release
acceleration follows from the numerical standards.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.codata_area`
from the repository root.
