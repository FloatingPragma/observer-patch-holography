# Can the joined ten carry the stationary prices of their independent divisions?

**Two sharp inputs exchange their price ordering when the disconnected link changes.** A single meter blind to the division cannot reproduce even the two means, allowing each division its own increasing recalibration of the reported mean. For a single fixed division a separate interference experiment excludes exact transfer of the meter's action.

[Rates](steady_bridge.json) · [Calculation](steady_bridge.py) · [Checks](test_steady_bridge.py) · [Ten-holder release](steady_pair.md) · [Earlier bridge comparison](fragment_meter.md)

## Same ten, same clock

Use the ten occupied holders from 1557806147 to 1557806862, zero exterior, parked faces and the four continuing counts A through D of the linked trial. The simulated comparison uses Level 202 radius 7,904 from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. In the independent control withhold the exchange after holder number 4, 5 or 6 counting from one. Keep its electric wait.

On each side start just before A. Pull back and sum the four active generators to form D. At each visit the recorded price is the squared cuts divided by 108 plus π/2 per odd sign, on independently stopped copies. Calibrate the stationary price Fᵢ by measuring this sum on each sweep line and using that line's projector. The minimum chord separation on each side exceeds .0038 numerically. On a general preparation, reading the line and its calibrated price gives the infinite sweep average in expectation. Add the two sides as F. Each term acts only on one factor, so even coincident product phases leave the sum unchanged. The smallest measured values in radians per sweep are

| Division | Left | Right | Sum |
|---|---:|---:|---:|
| 4 + 6 | 2.543306 | 1.740746 | 4.284052 |
| 5 + 5 | 2.052517 | 2.052517 | 4.105034 |
| 6 + 4 | 1.740746 | 2.543306 | 4.284052 |

These floors assume calibration error below 10⁻⁶ per side including spectral reconstruction. The checks allow this error. The line analysers and phases are supplied.

## Two inputs suffice

C denotes a positive rank, L a lower and U an upper. The first three positives and the last three positives independently carry alternating colour tensors. Both inputs below have neutral divisions after four and five holders. The added upper changes neither the measured charge nor the colour determinant. The identical sharp input has identical writes under either assignment. Only the independent control chooses a different link to withhold.

| Input | Mean at 4 + 6 | Mean at 5 + 5 |
|---|---:|---:|
| CCCLUULCCC | 9.457246 | 10.085359 |
| LCCCULCCCU | 9.998518 | 9.935367 |

For all sixteen layouts admitting all three divisions the middle division exceeds each outer one by more than .545. The first input alone forces at least .314 error somewhere on a common unshifted mean. The second input gives the stronger order reversal. This compares identical preparations without a retained cut flag. A meter conditioned on that flag can answer different questions.

## Even a fixed division encounters a discrepancy

For the first sharp input y let T = F/16 − I on the independent subspace. This is a contraction. Across both sides at most eight exchanges contribute π/2 each and four exposures to nine cuts of magnitude at most three contribute at most 3. Prepare the successful branch t = Ty coherently with one flag. On the complete 6,300-dimensional joined guide apply one sweep U with no projection back to the division.

The receipt lists probabilities ‖t + z Uy‖²/4 then ‖y + z Ut‖²/4 for z = 1, −1, i, −i with balanced arms, calibrated phase and matched writes. Count all flag failures as misses. Subtract the two opposite-port differences and multiply by 16. The result is the real or negative imaginary part of ⟨Fy,Uy⟩ − ⟨y,UFy⟩. The independent sweep gives zero. With U the absolute quadratures exceed .0399, .0165, .0644 respectively for the three divisions, using imaginary, real, imaginary.

For every Hermitian J commuting with U the corresponding difference vanishes. Cauchy bounds the observed contrast by 2‖(F−J)y‖. Thus exact action fails separately on each cut. This witness alone permits equality of means at a single specified cut. A different nonlocal price, a price including work of changing the division, or an independently calibrated asymptotic breakup experiment remains possible. Comparing stationary floors of two apparatuses alone cannot establish that conserved breakup cost.

Divide receipt entries by 10¹⁰. The minima are prices, the mean entries are probabilities obtained by reporting success on each spectral outcome with probability price/32. Assume 10⁻⁶ total absolute error per probability including rounding, simulated propagation, phases and calibration. Mean differences and each quadrature then cost at most 64 × 10⁻⁶. The estimates are conditional tolerances.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.steady_bridge"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_steady_bridge"
~~~
