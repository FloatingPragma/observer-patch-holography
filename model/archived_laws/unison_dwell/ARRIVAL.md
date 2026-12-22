# Do the signed transfers predict a rate outside their endpoints?

**2a · Yes under a calibrated Gaussian comparison.** On the eight further settlements, the next-rate forecasts gain **15.00 nats over cancelling the first response and 54.52 over reversing it**. The less model-dependent [individual sign comparison](ECHO.md) lacks resolution outside the endpoints in both panels. The two questions have different inputs.

[Plan](ARRIVAL_PLAN.md) · [Reader](arrival.py) · [Every score and receipt](arrival.json) · [Independent calculation](check_arrival.py) · [Differences](check_arrival.json) · [Tests](test_arrival.py)

## A comparison the receivers can make

After settlement, homes 0 and 79 or 319 verify the same prefix of active reports through the actual stop. No pulses were booked. For each write j, mark both corners of every edge with nonzero load transfer. Use as listeners at j+1 **all other corners**. This separation refers to the reporting corners. A listening home may still share a triangle or other measurements with a source. Later transfers can touch a listener. Their measured input is included in every candidate. The prediction uses all earlier rates and the load path. That path is exogenous under the calibrated comparison rule. This is a retrospective comparison of ordered readings from delivered journals.

Let P project onto the listeners, \(F_j=G^T J_j\) be the impulse and \(D_j,K_j\) the [measured exposure and restoring rule](BOUNDARY.md). At a given pair of clock settings the impulse shifts the position used by the next two half kicks by \(hD_jF_j\). The direct momentum term \(P F_j\) vanishes. The part of the next rate mean being tested is

\[
 H_{j+1}= -\frac{h^2}{2}P(K_j+K_{j+1})D_j F_j .
\]

Only off-diagonal terms can contribute. In particular this statistic does not isolate the diagonal curvature correction. To test gain b, add \((b-1)H_{j+1}\) to the next kick before its rate reading. The hypothesis at 1 is the original equation. The comparator at 0 cancels exactly this contribution, and −1 reverses it. In each law the added displacement is determined before the next rate by the reached reports. Later consequences of the displacement remain in subsequent predictions. Neither the adaptive exposure response nor the other routes from previous measurements have been switched off. This test measures a specified linear contribution at the reached clock settings. It does not estimate a total causal effect of replacing the preparation.

## Results and uncertainty

The [Gaussian reader](read.py) integrates over the unreported quadratures. At a write it scores only the listener subvector of the predictive normal, using the corresponding covariance submatrix. All current rates then enter the next prediction. The full-vector comparison is separate. The mask is fixed before seeing the current rates. No matching noise, injected particle or selection of large receiver outcomes enters.

| Panel | Listener values | Nonzero H entries | Unit vs cancellation, nats | Unit vs reversal, nats | Best gain | Retained gains at factor 20 |
|---|---:|---:|---:|---:|---:|---:|
| Earlier eight | 30,371 | 13,627 | 3.91 | 30.53 | 0.672 | 0.063–1.282 |
| Further eight | 34,070 | 16,354 | 15.00 | 54.52 | 1.112 | 0.605–1.619 |

The comparison is a follow-up on existing data, including the new panel used for the previously specified [clock experiment](BOUNDARY_PLAN.md). Both panels exceed the log threshold \(\log 40=3.689\) against each specified rival. The earlier cancellation result depends on one history. Dropping L2-4303 changes its gain to about −1.31 nats. Seven of the eight further trials favour unit response over cancellation. The largest single contribution is 4.33 nats. Scoring the entire rate vector instead gives 7.49 and 14.03 nats over cancellation on the two panels. Do not add these overlapping comparisons.

For a fixed observed past, the filter covariance is independent of b and the predicted mean is affine in b. Let A and B be the accumulated log score at unit gain minus those at 0 and −1 respectively. Then \(I=B-2A\) is the accumulated squared whitened mean slope. For \(I>0\), the score has its maximum at \(\hat b=B/(2I)\) and curvature \(-I\). The reported retained interval is

\[
 \left|b-\hat b\right| <
 \sqrt{(1-\hat b)^2+2\log(20)/I}.
\]

At each listener step the nominal density divided by the density at a specified true b has conditional expectation one given the complete preceding observations and load path. The product has expectation one even with intervening unscored readings. Thus the probability of excluding that b is at most 1/20 in this comparison. Two separate fixed rivals tested at 40 have the same union bound within one panel. No such bound is claimed over exploratory changes of instrument.

**Independent arithmetic.** A [second derivation](check_arrival.py) works at the midpoints of consecutive drifts. It transports the joint covariance of position and momentum and a single derivative of the predicted mean, using incident edges to compute the listener increment. It reproduces the two log contrasts for both masks over all 612 writes with maximum absolute difference below \(9\times10^{-14}\) nats. This tests the implementation. Both derivations assume the same instrument.

## A second detector and the open inference

The [randomized comparison](ECHO.md) takes only the last odd contacts and removes the change in the following kick. On the [further eight](echo_repeat.json) 1,470 terminal odd contacts have a next write. The log evidence against no response at the source is 38.14. At separate corners the log evidence against reversed, absent and prescribed transfer is −1.56, −2.15 and −2.01, all below \(\log20\). The simultaneous negative control is −1.51. This repeats the original failure to separate the three remote possibilities.

The Gaussian test uses a superposition of **all** measured transfers, both their predictable and random components, with a calibrated dynamical model for other fluctuations. Its success cannot be attributed to a single sign read at an independent station. The predictions are compatible with a classical monitored scalar. An identified packet in free flight, electromagnetic polarization, a distance measured independently of the chart, a force and a particle species are still open.

Run the [replay commands](README.md#replay) from the repository root.
