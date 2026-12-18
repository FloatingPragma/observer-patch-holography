# Are these observations of a settled sphere?

**Yes for measured propagation on matched preparations. The finite depth test failed.** This audit makes the separation executable. One program produces measurement records. A second fits an effective evolution from those records. It cannot import the simulator when run in isolated mode. A third tests the first infinitesimal step in the holographic construction on the same readings. None of these measurements shows that simply balancing loads produces a quantum field.

[Public readings](witness/) · [Independent reader](witness_reader.py) · [Checks and hashes](witness.json) · [Delivery](receipts.json) · [Depth test](depth_reader.py) · [Depth result](depth.json)

## Exactly what was recorded

* **1.** The [producer](unblind_acquire.py) freshly settles the entire 20-home sphere with seed 1801. The public byte stream contains 150 contact events, each written twice, three contacts per home for five passes. The [answer key](witness/homes.json) includes the opening loads, partners, ballots, flags and reciprocal histories. The reader independently checks the four load digits of every record, both endpoint copies, conservation, continuity, balance and the earliest complete minimum. The full replay also checks ballot service and randomness.
* **2a.** Hold that load journal fixed. Prepare fresh thermal corner meters and run all monitored comparisons for every probe trial. Four completed local rounds give 240 difference answers and 48 rate answers. In each trial record an early reading at all 12 corners, twelve kick signs, and a final reading after one, two or three further local rounds. The sign, early and late columns and all 288 preceding readings are saved. Pointer spacing is 1/512 with a range check before encoding. One count table per setting suffices because each trial has the same prescribed acknowledgements. There are 16,384 independent trials per separation and 4,096 with release disabled. This is a repeated-preparation experiment, never 53,248 views of a single undisturbed history. The thermal number is marginalized. No ideal oscillator trajectory, seed, occupation header, calculated mean, wave frequency or predicted spectrum enters the measurement files.
* **Delivery.** The [routing check](receipt_check.py) builds the signed packets from every trial. Both sides hold opposite versions of every difference. One incident owner supplies each corner answer. Home 0 and home 19 recover byte-identical sets of detector columns by their fifth delivery version. The archive uses a single shared copy of each column. This checks access after delivery, without a bound on bandwidth or a claim of real-time access.

## An effective description with a withheld prediction

The reader takes the first half of each file as calibration. By least squares it predicts early position from the preparation columns and late position from those columns and the random signs. The matrix of coefficients on the signs is the impulse response H. The sign design tests physical transmission. It also makes it possible to estimate the response with no knowledge of the initial state.

Test the hypothesis of a reversible linear recurrence $x_{r+1}=T x_r-x_{r-1}$ with symmetric T and first response $hI$. Estimate h from the mean diagonal of $H_1$ and T from the symmetric part of $H_2/h$. This model class is a choice. The numerical stencil, frequencies and round gain are unknown to the reader. The two means of its off-diagonal entries are −0.01159 and 0.12405 under a two-class split. The inferred first response is 0.33318. **All 30 inferred links match and there are no additional links.** The graph enters only after inference, for scoring. The symmetric recurrence and the choice to try two classes reflect prior knowledge of the problem. This is an implementation check with separated inputs, not a blind discovery of an unknown theory by an independent laboratory.

The forecast $H_3=h(T^2-I)$ is fixed from the first two lags. The third-lag calibration half fits the nuisance dependence of the late displacement on preparation records at that lag. It supplies no coefficient of the forecast response. Test on the remaining 8,192 third-lag trials.

| Root mean square on the final readings | Release on | Release disabled |
| --- | ---: | ---: |
| Remove the estimated preparation contribution only | 0.893 | 0.699 |
| Also remove the predicted kick | 0.794 | 0.807 |
| Wrong kick from the preceding trial | 0.979 | 0.801 |
| Use predicted kick alone and omit preparation | 1.637 | 1.491 |

The Frobenius error of the forecast relative to the directly estimated response at the third count is 0.321 on a measured norm of 1.448. The disabled arm gives 1.414 on a norm of 0.180. Propagation is measurable, and the fit has finite error. This experiment alone cannot separate a classical linear stochastic circuit from a quantum one, establish convergence, or measure an independent physical time unit.

## Ordered readings

Fix a mode using the second largest eigenvalue of the learned T. On the reserved trials use $R(Y-iJ/2)$, with Y and R the early and late residuals and J the signed probe. The measured ordered estimate is −0.1122 − 0.2776i with conditional standard errors 0.0101 and 0.0051. The action convention and the interpretation of a signed impulse as a commutator are supplied. The imaginary response depends on the signs. The direct polynomial check calibrates the impulse from the first half of this file, uses a further quarter for the marginal variances and measures the products on the last quarter. It gives −0.287 + 0.225i for the square channel and 2.49 − 12.27i for the fourth channel. Component errors for the fourth are 3.79 and 4.05, conditional on calibration. Coefficients and ordering are still part of the proposed dictionary. A product of two or four linear estimates assumes Gaussian pairing. It is not an independent measurement of that assumption. The [earlier channel audit](CHANNEL_CONTROL.md) shows exactly where the old reader used theoretical response coefficients.

## 2b · Does the same record support a normal translation?

Apply a deliberately restrictive **finite** version of the [normal translation](CHANNELS.md). At each corner remove the common spatial mean. Estimate the ordered covariance C between every late and early corner from the same signed trials. Form $A=4C^2$ and $B=128\pi^2 C^4$ entry by entry with disjoint groups for the factors. This assumes the Gaussian dictionary. Here a local reading is a corner minus the spatial mean. No normal wave number or continuum two-point function enters the fit.

If the field is translated in the normal direction with slope $b\beta$ and obeys the free wave equation, then its second normal derivative is $(\partial_t^2-\Delta)\alpha$. Holding the covariance fixed under equal translations of both ends requires the second derivative of that covariance to vanish. For this test use the learned spatial stencil $L=T-2I$, and the centred time difference on the three observed lags. Assume covariance stationarity so both time derivatives use the same difference. Dividing by two gives the necessary test
$$
 M+b^2B_2=0,\qquad M=A_1+A_3-2A_2-(LA_2+A_2 L^T)/2 .
$$

The best real multiplier $b^2$ on all pairs without a positivity constraint is **−0.0883 ± 0.0020**. With the physical constraint the least-squares diagonal fit chooses zero and leaves the entire discrepancy. Mean diagonal B is 1.046 − 1.806i whereas mean diagonal −M is −0.181 + 0.109i. Errors use 16 group deletions conditional on the learned stencil and nuisance regressions. A synthetic constant spatial mode with a known positive squared coefficient of four returns four to roundoff on the same checker.

This rules against this small-sphere, unsmoothed, second-difference implementation in the sampled regime. A coarse time stencil, nonstationarity, the mean subtraction and the order of regularization all matter. The [continuum proof](CHANNELS.md) takes the field limit before local products and the long filter. These finite data do not verify those limits. No interior clock or de Sitter metric follows from this test.

## Run the independent check

From this directory use the repository Python environment. The first command can also run in a clean folder containing just the reader, its result file and witness directory with NumPy installed.

```sh
../../../.venv/bin/python -I witness_reader.py
../../../.venv/bin/python depth_reader.py
```

From the repository root, run `python -m model.candidate_laws.chime_v2.receipt_check` for the separate delivery check. The [acquisition code](unblind_acquire.py) is only needed to generate a new package. One trial first checks numerical parity with the original scalar sampler. Measurements beyond the first trial use vectorized application of the same local comparisons.
