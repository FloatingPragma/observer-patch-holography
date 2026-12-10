# What energy remains after the charged stock goes out and comes back?

Observer 10 sends a tagged negative stock to observer 13 and receives it back. Its original birth partner stays at 11. The two exchanges restore all material readings and the longitudinal electric field. The time between them changes how much energy remains in the freely evolving field. Two local work readings predict the later field energy, the fraction of trials that restore the field vacuum, and the sign of a distant observer’s electric reading. These are simulated acquisitions on the complete registered Level 1 sphere. [Counts and calibrations](readings.json) · [Replay](measure.py)

## Three observers and two independently calibrated meters

The registered strict birth at 10–11 left the lower weak stock of charge −e at 10 and the neutral upper stock at 11. Of the three archived births this is the first with an enrolled neighbouring vacancy, observer 13. The reciprocal records establish both stock readings and the enrollment. The experiment uses fresh matched preparations with that herald, parks other exchanges, and balances the charge with three colour thirds at 75, 76 and 77. The initial electric field has the measured divergences, zero curl, and the declared radiative vacuum. These preparations are supplied. The full dressed exchange takes the stock to 13, issuing +3 thirds on the 10-to-13 seam. Its inverse returns the same lower stock. Ordinary comparisons of a single with these stocks preserve the material readings. The two translations of the tag are booked. The intervening field runs its ordinary source-free step, one step per comparison on the specified continuing records. [Archived sharp records](../../row_30/cap_reading/README.md) · [Material exchange, field step, action and clock](../../../SPEC.md)

The first meter measures field work at the charging seam. Write E for the electric readings in thirds, B for the magnetic face readings, C for oriented face boundaries and A for the face areas. Use the conserved field energy

$$
 H_f=(E^TE+B^TAB-hB^TC^TE)/(2\kappa),\qquad h=1/3,\quad\kappa=18 .
$$

A sudden write d to seam s changes this energy by $(dX+d^2/2)/\kappa$, where $X=E_s-h(CB)_s/2$ is its centered local quadrature. Each endpoint can reconstruct the same work with reversed orientation. Independent, matched quadrature banks sample X just before each write. Adding the two readings gives $[d(X_{out}-X_{back})+d^2]/\kappa$. This is mean work on the field. The reference’s static electric contribution cancels. A separate calculation advances every raw seam and face and evaluates the conserved energy before and after the complete sequence. [Conserved finite action](../../../SPEC.md#electric-seams)

The second meter counts the occupations of all 26 radiative modes on the returned charge sector. These joint mode analyzers are supplied. Each mode’s energy spacing is independently calibrated on fresh copies by preparing a coherent reference between zero and one quantum, advancing one field record and reading its sine quadrature. If the step phase is θ, the conserved quadratic energy’s gap in these units is Ω = sin(θ)/h. The raw seam/face step verifies this relation on every mode. Each calibration uses 4,194,304 shots. The finite uncertainty in all 26 gaps enters the reported calorimeter intervals. The separate endpoint 0–3 measures an ordinary signed seam quadrature on signal and idle replicas. It is the first address-ordered seam disjoint from 10–13 that shares a field face. [Vacuum covariance and clock construction](../../row_28/cap_modular_clock/README.md)

## Two held return times

Only the local work at **two** field records, 0.12644–0.13271, sets the strength for the forecasts. The charge sign, chart, face schedule and action calibration are shared inputs. For one mode with surveyed stiffness λ, write $u=C_s A^{-1/2}U_i$, with U its normalized eigenvector in area-scaled coordinates. A sharp unit seam write displaces the mode. Its inverse after n free steps multiplies the initial displacement by $e^{-in\theta}-1$. The resulting occupation mean is
$$
 (d^2/\kappa)\,u^2(1-\cos n\theta)/(\lambda\Omega).
$$
Thus the same fitted strength predicts both energy, the sum of Ω times those means, and the total quantum count, which is Poisson for the displaced vacuum. Its fitted interval is 0.48413–0.50812. No held counts or fitted rest energy enter. The independent raw-field evolution and the mode calculation agree. The signed remote amplitude follows from the same modes with the square root of this strength and the measured direction.

| Wait on the field record | Predicted field work | Local source work | Calibrated field calorimeter | Predicted 0–3 electric excess in thirds | Held 0–3 reading |
|---|---:|---:|---:|---:|---:|
| 4 | 0.23828–0.25009 | 0.24305–0.24932 | 0.23310–0.25964 | +0.20246 to +0.20742 | +0.19219 to +0.21326 |
| 7 | 0.10358–0.10872 | 0.10297–0.10924 | 0.10061–0.11381 | −0.02188 to −0.02135 | −0.03321 to −0.01214 |

Of 1,048,576 fresh terminal trials per delay, **923,961** returned to the radiative vacuum at four records and **976,708** at seven. The predicted vacuum fractions were 0.87970–0.88505 and 0.93038–0.93356. The corresponding counts of two or more quanta were **7,595** and **2,520**. Their measured intervals, 0.00689–0.00761 and 0.00220–0.00262, overlap the independent forecasts 0.00687–0.00755 and 0.00225–0.00249. The receipt includes the one-quantum outcomes, controls and the uncertainty of the shot model. Gaussian quadrature intervals, exact binomial and Poisson intervals and Hoeffding bounds for phase calibration give joint coverage above 99% by the union bound.

## What the charge and momentum records decide

The immediate return has exactly zero field excess. Moving the neutral stock on a matched load preparation or holding the charge at home leaves the field vacuum with probability one. Conversely, a charge-free field driver can apply just the circulating part of the two opposite writes. The removed longitudinal component is static throughout the wait and cancels on return, so this driver reproduces every outgoing field mean and occupation while the charge stays at its source. Checking the intermediate charge at 13 on separate replicas distinguishes those histories.

These measurements connect local work at the source to energy received by the field, including the vacuum-return outcomes. They identify no loss of a resting particle’s energy. Every source and reference stock returns, and adding any constant per conserved load to its proposed energy leaves every delayed-return distribution unchanged. The field quadrature and quantum counts supply no mechanical momentum for the material tag or the switching apparatus. The original free-mass inverse still needs an independently measured impulse and kinetic gain on the same freely released excitation, with a justified mass shell, or a calibrated energy comparison across a different resting occupation. OW-02 remains Open. [Finite mass-shell test](../../solutions/row_02.md) · [Independent bound transition of the same charge type](../stationary_recoil_lines/README.md)

Release `20261203-electric-seams-v1`. The replay checks the Level 1 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` and the archived journal, primary rows and electric cohort. It uses the declared quantization of the field and the displacement of the vacuum by a booked electric write. The journal authenticates the tag, vacancy and wiring. The calorimeters, exchange timing and prepared field references belong to the simulation. With the release mounted and the Collider sibling checkout available, run from RER

```sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.closed_field_work.measure --verify
```
