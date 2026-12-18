# 2b · Returns recorded on the 5,120-home sphere

[Construction of the clock](CLOCK.md) · [Inputs](pulse_data/) · [Results and hashes](comparisons.json) · [Order of tests](PLAN.md)

**The clock matters.** In the two direct experiments 256 triggered trips returned the right sign. A timer built from the field assigned shorter durations to later trips with equal count lengths. A separate comparison between inferred moving-clock rates and optical times missed at two of three separations. Both experiments are surface tests on the same settled load journal.

## Preparation

The level 4 sphere, seed 1805, settled after 409 passes with 703 strict repairs. All enrolled gateways used the same fair comparison as on the four primary spheres. The final presence flag was 1. Each home had 2,048 acknowledged preparation rounds and 44 free rounds, with comparison positions read weakly at count zero and after each free round. Counts label local events, independent of delivery. Kicks are applied after the read. The chosen central address is corner 582, furthest in graph hops from a fivefold vertex with ties settled by label. Consecutive coordinates are found from adjacency in its regular triangular neighbourhood. No inferred depth is assigned to those corners.

[Acquisition](pulse.py) runs the entire sphere on fresh thermal preparations, summing out all initial numbers and preparation readings. It propagates the unconditional means and covariances in a basis diagonalizing K. At a half difference the mean momentum changes by −hkx/2 and the momentum variance receives independent recoil sk/4. At a rate comparison the mean position changes by hp and the position variance receives s/2. Linear propagation applies to the entire covariance at each step. Independent draws from the resulting Gaussian followed by the sparse local dynamics give the exact ideal **marginal** position sampler in real arithmetic. Repeated probes have independent variance 1/2 in both imprecision and recoil. The observed positions, source signs and counts are the inputs to the return comparisons. These auxiliary trials have no archived preparation pointers. They cannot individually support a reconstruction conditioned on all the preparation records.

The clock aperture acts on recorded positions by $(I+4K/8)(I-K/8)^4$ at the chosen receiver. The polynomial is one at zero and has zero derivative there. It suppresses short-wavelength oscillations of an isolated lattice kick. Its support extends to five hops. Acquisition of the clock therefore assumes delivery of local readings for later analysis. The triggering detector itself uses a single corner. These pilots used a numerical check of the local lattice response to choose aperture, delays and trigger. No parameters of the repair or memory gates changed.

## A signal that actually returns

[Relay](relay.py) runs four matched copies per trial. All use the same settled load and independently prepared meters. An independent sign times 10,000 marks the local kick. On the active copy the relay sends one kick with the received sign as soon as the magnitude of its reading exceeds 370 after launch. It replies on that same field. At the sender subtract the reading of a passive copy with the same launch but no reply. Record the first difference over 370 in absolute value. Apply the same comparison to two passive copies as a false alarm control. The fourth copy launches the clock pulse at release. Every home acknowledges the same local count sequence in each copy.

For each trip the clock adds the signed aperture readings divided by 10,000 between emission and reception, with half weight at both ends. Ratios of mean integrals cancel the unit. In the first experiment the fluctuations of the pre-kick baseline were large. Subtracting the reading at count zero from every clock reading reduces the uncertainty. This second analysis was chosen **after** those first data. It is unbiased for a fixed interval because the initial reading precedes the independent signed kick. The timing events come from different copies. The second experiment fixed both analyses before acquisition. Its direction is the next of the six regular directions. Errors are propagated standard errors from 32 independent four-copy groups per launch setting.

| Relay | Launch counts | Return counts | Integral ratio | After baseline subtraction | Finite prediction | Logarithmic prediction |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| 102 | 14, 24 | 24, 34 | 1.666 ± 0.064 | 1.545 ± 0.008 | 1.546 | 1.547 |
| 1245 | 14, 24 | 30, 40 | 1.627 ± 0.066 | 1.491 ± 0.006 | 1.483 | 1.492 |
| 224 | 15, 22 | 25, 32 | 1.315 ± 0.048 | 1.353 ± 0.005 | 1.356 | 1.363 |
| 1782 | 15, 22 | 31, 38 | 1.328 ± 0.047 | 1.334 ± 0.006 | 1.323 | 1.328 |

These are fixed-address relays. The logarithmic prediction is the ratio of log(receive count / launch count) at the two starts. A constant-rate clock gives one on every row. The finite prediction integrates the deterministic signed response of the comparison law over the measured endpoints. It uses no fitted radius. The comparison tests the clock integral given the detected endpoints. It does not predict from independent ranging which count will fire the detector. Every trip was retained. No passive control triggered. The finite experiment can reject a constant rate for this instrument. Choosing another instrument that counts the rounds is physically possible.

## Moving rates and travel

The [separate strip comparison](pulse_read.py) uses corner 582 and three other corners at 2, 4 and 6 rows. From each launch address read 32 independent opposite-sign pairs for timing and another 32 for travel. Each trial uses all local pulses and subtracts the mean of 907 distant reference readings to reduce common drift. At count 26 use the smeared responses $G_{ij}$ to form $q_j=\sqrt{G_{00}G_{jj}/(G_{0j}G_{j0})}$. In the timelike continuum this compares the moving and stationary intervals between events at those addresses. The measurement is a two-event proxy for the rate on a straight trajectory. It does not track a moving recipient.

The independent travel trials sum each response along a transverse row. Integrating $1/\sqrt{t^2-x^2-y^2}$ over its supported transverse interval gives a constant after arrival. Hence for infinite strips in the continuum the time integral of the source-row response minus the destination-row response divided by the plateau gives the transit time. The finite reader averages cutoffs 17 to 23, using the central plateau over counts 10 to 20. Rows have finite length and the signals ring. Use the two measured transit times on either side of reflection at count 26. Integrate the central clock over that interval in units fixed by the mean of $tG_{00}(t)$ at counts 16 to 32. This gives B, a dimensionless estimate of central elapsed time. The static prediction is $q=1/\cosh(B/2)$. This experiment assembles the path from reciprocal launches. It differs from the triggered test.

| Corner | Measured q | Travel prediction | Difference ± jackknife error | Difference from the exact finite mean transfers |
| --- | ---: | ---: | ---: | ---: |
| 1790 | 0.98524 | 0.98556 | −0.00032 ± 0.00144 | −0.00002 |
| 12 | 0.96486 | 0.94106 | +0.02381 ± 0.00169 | +0.02690 |
| 1793 | 0.83222 | 0.86377 | −0.03155 ± 0.00154 | −0.02951 |

The last column runs both estimators on noiseless impulse means. It predicts the two misses without modifying any clock. The finite apparatus itself fails the continuum identity. A single level does not establish that these estimators converge. The [smooth-probe theorem](CLOCK.md) uses different ordered limits. The central pulse at counts 16 and 32 gives a ratio 1.976 ± 0.007 against 1.970 for the finite apparatus and 2 for the limiting clock.

Both studies are ideal meter simulations. The one-impulse budget of [CUTOFF](CUTOFF.md) covers each strip trial. The triggered experiment has up to two kicks in one copy and discontinuous decisions. Its numerical results have no small fixed-cutoff guarantee. At a fixed level the two-kick experiment can also be approximated by finite gates. Clip the clock sum and round each input, first for a fixed finite horizon. The passive and active detectors have independent final imprecision at each test conditional on the past, hence a bounded density there. The probability of a threshold ambiguity is bounded by a constant times the bin width times the finite number of decisions. Up to the first ambiguity the two feedback strings agree. The same projection bound applies with the deterministic-displacement term enlarged to allow both kicks by the triangle inequality. Increase the clock clip last. This is an existence argument, without an implementation at the resulting size.

## Audit of calibration and shared inputs

[Changing the aperture](APERTURE.md) changes the timing ratios. The timer combines 79 corners on a separate copy and includes the two relay addresses. A single sender corner can even give a negative interval. The denominator of the short equal-step clock in [CLOCK](CLOCK.md) is taken constant and cancels between interval ratios. It was not measured independently. The strip analysis sets its scale using the mean of t times the response, motivated by the proposed inverse-delay law. Its travel trials are independent of its timing trials, but both q estimates use the same clock readings. A separate split removes that sharing and preserves the large discrepancies.
