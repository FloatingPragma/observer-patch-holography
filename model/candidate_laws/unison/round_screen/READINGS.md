# Two ways to infer the equatorial measurements

**2a → 2b.** In the five-echo settlement, an observer can fit separate responses to the same launch using the rate and position columns of the received journal. The field interpretation predicts the relative strengths of two families of lines. If both measurements represent the retarded response of the isotropic quiet Gaussian field, those predictions agree to 0.4% across the tested lines. The original fluctuation measurement has much larger uncertainty. No direct reading of a detector at a reconstructed latitude is available.

[Response calculation](response.py) · [Results](response.json) · [Fluctuation calculation](bands.py) · [Estimates](bands.json) · [Quiet check](QUIET.md) · [Angular calibration](MODES.md) · [Transfer identity](LATITUDE.md)

## The pulse experiment

Use the impulse amplitude F recorded at corner a in opening 97 of [the series](records/series/). For comparison also use opening 1 on 1804, 2804 and 3804. Write wᵢ for the lumped areas, nᵢ for the unit directions and m=c₀/(2R) for the pin. For each degree ℓ = 0 through 4 project a column of reports r onto

    Sℓ(r) = Σᵢ √(wᵢ/wₐ) Pℓ(nᵢ·nₐ) rᵢ / F.

This is a zonal reading on all 642 corners. At age j counting the launch write as 1, fit Sℓ(rate) to a cosine of θ(j−1/2) and Sℓ(closing pin) separately to a sine of θj. For each detector and degree fit the amplitude and θ on the first 64 readings. Search the positive frequency interval below π before local refinement. The remaining 35 ages in the series, including the five probes, are held. No Legendre degrees are fitted across one another. No quiet variance enters the frequency estimates.

In the ideal continuous wave a momentum impulse gives rate response g cos(ωt) and pin response mg sin(ωt)/ω. For a canonical oscillator in its ground state the retarded sine response with coefficient g/ω corresponds to positive frequency covariance g exp(−iωt)/(2ω). Indeed the commutator is the difference of the ordered covariance and its reverse, and the absence of negative frequency then fixes the positive part. Thermal noise can change the symmetric covariance at fixed retarded response. This is where the quiet hypothesis matters.

With E = θR/(hc₀) and amplitudes a from rate and b from closing, the two inferred coefficients of Pℓ in the elementary kernel in units 1/(4πR) are

    dᴾ = (ℓ+1/2)a/E,              dᶻ = (2ℓ+1)b.

The factor 2ℓ+1 assumes the remaining angular directions have the same response. The [mode audit](MODES.md) shows two unexcited quartets and a redistribution control. This is a test of the continuum normalization on the excited directions. The discrete kick and drift sequence has a known difference. A single exact line of unit spatial transfer gives a = sec(θ/2), b = mh/sin θ, so dᶻ/dᴾ = θ/[2 sin(θ/2)]. Even an ideal discrete reading leaves a deviation of about 0.31% at degree four.

| Degree | Rate energy | Pin energy | Rate coefficient | Pin coefficient |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.50001 | 0.50002 | 1.0000 | 1.0000 |
| 1 | 1.50051 | 1.50053 | 0.9994 | 0.9996 |
| 2 | 2.49554 | 2.49552 | 1.0009 | 1.0020 |
| 3 | 3.47770 | 3.47750 | 1.0019 | 1.0037 |
| 4 | 4.45653 | 4.45662 | 0.9963 | 0.9996 |

In the series the largest held relative error is 0.956% for rate and 0.832% for pin. These are waveform errors. The high signal relative to pointer noise still lets an observer reject equality of the raw record distributions in [the first-launch comparison](FIELD.md).

## Comparing the two line families

Infer the Wick square coefficients A from dᴾ and infer the Wick fourth coefficients B from dᶻ by multiplying the Legendre series separately, then swap the detectors. Keep both estimates. Compare the coefficient of B at total elementary degree n and angular degree ℓ with the corresponding A coefficient times (n+1)(n+2)−ℓ(ℓ+1). Their energies differ by one in the ideal cylinder. This uses the [adjacent-line theorem](LATITUDE.md), with no adjustable gain. On the four histories, both orientations and nine lines the largest absolute departure of the ratio from one is 0.00394. Increasing only the closing gain by 12.5% pushes every forward ratio above 1.59 and every reverse ratio below 0.80 on the series. The [test](test_quiet.py) retains this control.

At equal bearing and Laplace argument s/R=1 the series predicts the following dimensionless covariance through bulk degree four. The sum uses the actual fitted constituent energies.

| Latitudes | A from rate | A from pin | Ideal through four |
| --- | ---: | ---: | ---: |
| 0°, 30° | 0.74134 | 0.74153 | 0.74032 |
| 30°, 30° | 0.89590 | 0.89601 | 0.89486 |
| 30°, −30° | 0.47877 | 0.47899 | 0.47816 |

The two instruments share the same realization and calibration. Their spread is not a statistical error bar. These are predictions obtained by interpreting two linear responses through a quantum model with Wick pairing. There is no independently measured quartic interaction, normal displacement, or proof of higher Gaussian bulk moments here.

## The independent question about fluctuations

In the [original plan](PLAN.md) the three largest histories had 11, 4 and 8 disjoint 16-count blocks after 32 initial counts. Use the conditional mean at the start of each block and subtract the force response through the block. For each mode estimate the two normalized starting axes by generalized least squares. Subtract the known noise trace from their squared length, then add the canonical ordering term. The [convergence argument](CONVERGENCE.md) gives the factor relating this number to an angular coefficient. The term from operator ordering is supplied and cannot be inferred from diagonal pointer noise. Use products from distinct blocks as in the [latitude reader](LATITUDE.md).

The estimated elementary powers from degree zero to four were 1.049, 0.996, 0.917, 1.035 and 1.042. Descriptive standard errors were 0.316, 0.140, 0.081, 0.109 and 0.064. The three latitude predictions were 0.750, 0.861 and 0.527. Deleting each block in turn gave estimated errors of 0.333, 0.471 and 0.157. These hold the measured pulse frequencies fixed. They omit systematic calibration uncertainty. The largest elementary-sum shift error is 0.04564. At (n,ℓ)=(4,4) the strength residual is −3.81 with error 14.30. The omitted-uniform-mode estimates for the three latitude pairs are 0.031, 0.038 and 0.038.

This fluctuation comparison leaves the channel relation poorly resolved. The [conditional vacuum bound](QUIET.md) instead uses the known instrument plus a separately checked ensemble prediction on the later reports. They answer different questions.
