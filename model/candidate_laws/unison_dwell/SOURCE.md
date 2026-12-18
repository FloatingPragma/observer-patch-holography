# Can the same observers see a load transfer in a separate meter?

**1, 2a and 2b · Eight Counter spheres.** Yes, with limited precision in the selected class. The two end receivers can compare the transfer record used to infer a finite entropy with a signed rate pattern on the same opening. The controller can hide the sign completely. There is no area, inertial mass or gravitational coupling measurement here.

[Load cases](counter_motif.json) · [Estimator](source.py) · [Results and digests](source.json) · [Checks](test_source.py) · [Finite recording](bins.json)

## One preparation

Use every [Counter booking](COUNTER_PLAN.md). The receivers are 0 and 79 or 0 and 319. They read each centre’s terminal contact on its second comparison and each tip’s on its first. Both take place in the first active write. Read that write’s corner rates and, when present, the next write’s recorded busy decisions. There are no launches. All eight histories supplied both writes. The selection rule comes from the earlier [Dwell experiment](MOTIF.md). This follow-up and its controls are exploratory and reuse the Counter records. No Dwell observations are pooled with them.

| Opening | Cases | Destinations in order i, a, j, b | Inside transfers | Outside transfers | Expected K, nats | From outside transfers, nats |
|---|---:|---|---:|---:|---:|---:|
| Central | 16 | 2, 7, 2, 5 | 7 | 5 | 0.3466 | 0.4332 ± 0.1501 |
| Inside tip | 8 | 6, 2, 0, 0 | 6 | 0 | 0 | 0 |
| Outside tip | 12 | 0, 0, 7, 5 | 0 | 7 | 0.6931 | 0.8087 ± 0.2001 |

The [four-outcome proof](MOTIF.md#exact-implication-and-alternatives) applies because the comparator is unchanged. For opening classes with inside probability p the outside terminal moves with probability (1−p)/2. Call the signed change there J, in the lower-numbered home’s convention. Thus

    K = E log(number of outside completions) = 2 log(2) E J².

The central opening saturates S+K = log 4 on the specified projection, not on an arbitrary journal. The table gives one conditional sampling standard deviation under fair signs. Pooling estimates a weighted mean of these K values, with the observed mix of opening classes. Pooling never makes that mixture a central opening.

## A second instrument

The first rate y has the [opening covariance](OPENING.md) C at the calibrated variance 1.5. In column convention replace the selected transfer coefficient by β. If μ includes every measured transfer at unit gain and u is the sum of the selected signed impulses, the conditional mean is μ−u+βu. The complete load path can be conditioned on because the independent comparison contrasts fix it. The other contacts remain in the prediction. No paired stream, latent oscillator, absolute phase or future rate enters.

With I = uᵀC⁻¹u and s = uᵀC⁻¹(y−μ+u), add I and s over independent bookings. Then s/I has conditional mean β and variance 1/I. The log scores at unit gain relative to omission and reversal are s−I/2 and 2s. These alternatives change the generator response while keeping the same load rules. All intervals are pointwise 95% Gaussian intervals under the stated calibration. The comparisons overlap.

| Contacts tested | Moves | Estimated gain | Interval | Unit minus zero, nats | Unit minus reversed, nats |
|---|---:|---:|---:|---:|---:|
| Outside terminal | 12 | 1.014 | 0.076–1.951 | 2.25 | 8.86 |
| Inside terminal | 13 | 1.349 | 0.482–2.215 | 4.34 | 13.81 |
| Both terminals | 25 | 1.195 | 0.557–1.833 | 6.56 | 22.57 |
| All first contacts across the write | 524 | 1.036 | 0.885–1.187 | 90.26 | 349.07 |

The all-contact precision cannot be assigned to the outside comparison. The unit response is in the simulator. This test establishes sensitivity to that response.

**Hide the selected transfers from the fit.** Delete all 36 outside terminal impulses, including the zero ones, from the subtraction. Stack their known response columns into B separately on each sphere. The other measured contacts can still be correlated with these transfers. Set

    V = (BᵀC⁻¹B)⁻¹,    Z = V BᵀC⁻¹(y−μ_other).

The implementation checks full column rank. Conditional on the load record and the unit-gain instrument, Z has mean J and covariance V. The common factor 2 log(2)/36 converts each pooled sum below to nats. The last column conditions on the observed load paths and includes correlations between corners. It excludes allocation variation and calibration uncertainty.

| Comparison | Estimate, nats | Rate noise, one standard deviation |
|---|---:|---:|
| Σ J² from the transfers | 0.462 | — |
| Σ JᵀZ after comparing the two instruments | 0.429 | 0.225 |
| Σ (ZᵀZ − tr V) with no selected signs in the estimator | 0.404 | 1.049 |

The two conditional variances before normalization are JᵀVJ and 2 tr(V²)+4JᵀVJ per run. The last estimate is too noisy to distinguish zero. It still uses the other measured transfers and a calibrated noise model. A negative estimate in an individual class is possible. This comparison supplies a conditional moment of the meter. It does not identify this number with total work or energy. Squaring a sum of kicks includes cross terms and the instrument also exchanges energy with its probes.

## What the hand can never tell us here

Only 8 of the 24 corners in the outside comparison report a busy decision at the next write. The expected count from the Gaussian marginals is 8.69 with the term, 7.90 without it and 9.01 with just that term reversed. The other impulses break the symmetry for a subset. These counts share noise and have little resolving power.

There is a stronger exact ambiguity. Reverse the coefficient of **every** load impulse, keeping all load comparisons. Take the initial oscillator quadratures to their negatives. At every simultaneous comparison negate and exchange the two independent errors, so the reports become (−hi,−lo). Their difference, and hence the allocation, is identical. Negate every other oscillator noise. The coherent equations are linear at a given exposure. Induction gives opposite signed rate, pin and closing records and identical absolute rates. The counters, triggers, hand phases and stop agree. Couple the sign readouts with the same draws. All these transformations preserve the input distributions in the no-launch protocol.

This proves equality in law on the load, decision and hand projection, including time ordering. The proof excludes hashes of hidden signed columns from that projection. Full commitments change. The algebraic [control](source.py) checks 117,240 comparisons and 39,660 shares against the delivered reports. It generates no extra histories. With calibrated signed orientation, the first-write rate comparison resolves the alternative. A convention reversing the entire measuring apparatus would require an external orientation check. Neither sign is an identified electric charge.

**Open implication.** To infer gravity through the finite entropy route, the same source comparison still needs an independently calibrated transverse-area response at matched proper volume, the stress weighting and their common normalization. A detector responding to the implemented drive alone predicts the data above. The [geometric test](LIFT.md) gives a separate reason to keep that alternative.

From the repository root, use the [replay commands](README.md#replay). The source estimator also checks that the two recorded orientations of a transfer agree.
