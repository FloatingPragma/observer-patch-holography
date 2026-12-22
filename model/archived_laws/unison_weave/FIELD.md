# What a receiver can predict without the round metric

**2a · On three 320-home histories, the recorded signs reduce the mean squared rate error from 6.926 to 6.195 compared with ordinary transfers.** This prediction uses the incidences, measured calibration and instrument form. No round radius, area, mode shape, opening temperature, pin coefficient or numerical precision is passed to this predictor. A separate test using the specified instrument finds a discrepancy in the signal strength.

[Edge estimates](edges.json) · [Forecasts](forecast.json) · [Specified gain](field.json) · [Checks](test_weave_readings.py) · [Pin calibration](PIN.md) · [Distant predictions](TRANSPORT.md)

## Learn the coefficients before choosing coordinates

Home 0 and home 319 verify their deliveries. Use one copy of every active origin report. This follow-up uses the longest Level 2 history, L2-8303 with 934 active writes, to calibrate the detector. Freeze every coefficient for L2-7303, L2-9303 and L2-17303. The duration selects a sufficiently long training history. These trials had already been inspected in other analyses. The test is retrospective. It uses within-write precedence and assumes the specified ordering of the instrument. The home need only do the calculation after delivery.

For seam e, the opening report o is the mean of the two endpoint readings. Its closing report is c. The closing report and the next opening measure the same quantity. In the independent Gaussian instrument both have variance 1/s around this quantity. The rate report y has error variance R=1/(2s) around the value driving the drift. Thus R is estimated by averaging the squared differences of adjacent closing and opening reports and dividing by four. The known variance ratio is part of the instrument model.

Let X be the unknown matrix taking a rate into the change in the opening signal under drift. Each row has two entries, indexed by the seam's corners. The [estimator](edges.py) solves the two equations per seam

    (Σ y yᵀ − T R I) Xₑᵀ = Σ y (cₑ−oₑ)

with y restricted to these two corners. The correction removes rate measurement error in expectation. The position drift disturbance and the opening and closing meter errors are independent of the true driving rate under this instrument. Stopping depends on the contrasts, independent of the position averages and their disturbances. This argument does not claim exact unbiasedness of a finite inverse.

All 480 fitted pairs have the correct orientation. Compare them **after fitting** to the specified matrix hG, where G is the area-normalized weighted incidence. Relative matrix error is 1.054% in Frobenius norm. The three cosines between the first excited subspaces of XᵀX and the reference are all above 0.9999. The fitted lowest eigenvalue is positive, about 0.0000605. No exact zero was imposed. On the other three runs the noise-corrected edge losses are 6.371 for the estimated pairs, 6.717 for one fitted common edge strength, 6.369 for the round reference, 27.169 for zero and 89.884 for reversed pairs. This score subtracts T R times the squared coefficient norm before averaging. The estimated pairs beat the common coefficient on all three runs. These observations support a nonuniform local response. They do not establish a unique embedding or physical length scale.

## Predict a different reading

For the [rate forecast](forecast.py) let J be the actual load change at the lower-numbered home on each seam. A equals J multiplied by the recorded sign of the gaining home, collected after its contacts and before the rate reading. This includes strict repairs. With opening pin reading b, make the prediction from the previous rate, current openings and signed movements

    predicted yₜ = yₜ₋₁ − Xᵀ oₜ − a bₜ + γ Xᵀ Aₜ .

Estimate a by the previous-rate projection in [the pin comparison](PIN.md), and γ by least squares on the training history. They are 0.06182 and 3.06688. Keep both fixed under every control. Start at the second write, so no opening temperature is needed. Across 28,188 subsequent corner rates the uncorrected mean squared errors are

| Signed | Omit impulse | Ordinary J | Reversed sign |
|---:|---:|---:|---:|
| 6.1953 | 6.4893 | 6.9255 | 7.3067 |

Signed gives the lowest error on each trial. The controls use the same fitted coefficients. γ absorbs source scale and drift. The fit cannot establish their individual normalizations. The [tests](test_weave_readings.py) disable the round chart and vary unseen readings. These predictions concern a discrete response. The continuum limit, quantum uniqueness and radial continuation need other comparisons.

## Does the specified law get the strength right?

Use the [registered chart and precision](../unison/round_screen/law.py) for an independent normalization test. The [reader](field.py) takes X=hG, a=hm and tests a multiplier of 1 on GᵀA. Define K=GᵀG+m²I and U=Δy+h(Gᵀo+mb). For the opening write use y without differencing and halve h in U. Conditional only on opening loads, appointments, contrasts, movements, hand signs and the resulting stop, U has mean GᵀA. Its Gaussian covariance follows by cancelling the true positions and adjacent momenta in the [two half steps](../unison/candidate.py).

* After the opening, the two independent half-kicks contribute (s/2)K, the measured positions contribute (h²/s)K and the differenced rate errors contribute I/s.
* At opening the covariance is (1.5+1/(2s))I + (s/4+h²/(4s))K. The 1.5 uses the specified initial momentum variance.
* The common rate error gives adjacent covariance −I/(2s). More distant blocks vanish. Whiten each spatial eigenspace by tridiagonal elimination. The later-only comparison drops the first row and column before whitening.

| Panel | Gain ± model standard error | Later only | Log score gain against ordinary, all writes |
|---|---:|---:|---:|
| L1 | 0.8991 ± 0.0552 | 0.8840 ± 0.0631 | 327.87 |
| L2 | 1.0466 ± 0.0184 | 1.0388 ± 0.0192 | 3,880.16 |
| L2 without L2-8303 | 1.0763 ± 0.0268 | 1.0709 ± 0.0286 | 1,868.72 |

The log comparison uses the original unit strength on both sides. The L2 gain estimate is **2.53 standard errors high** (unadjusted two-sided p = 0.0114). The offset survives dropping the opening or the longest trial. Independent reconstruction using the opposite endpoint and a banded solve reproduced the estimate. A generator audit reproduced the reduced innovations to within 9×10⁻¹⁴. These checks found no ordering or sign error. We retain the discrepancy and the original law. The comparison is a likelihood of U, integrated over the opening measurement errors. It is not conditional on the measured openings or a likelihood of all the raw data. The [last minority path](MINORITY.md) and distant response use different projections of these same trials.
