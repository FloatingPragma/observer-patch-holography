# A growing radar survey from two journals

**2a and 2b.** Count from the release of each station's clock. On [Duplex](records/duplex/), after five working entries, home 0 sent a positive sign from its own spin count. Home 15 measured that sign at 9 and answered with a negative one. Home 0 recovered the answer at 13 and sent another negative sign. Alternating the sender gave eight signed transmissions, **four round trips measured at 0 and three measured at 15**. Both could assign a time and range to a reflection using only their own send and return readings. They could then check that assignment against the other station's clock. The geometric comparison is retrospective.

[Experiment plan](EXCHANGE_PLAN.md) · [Receiver and controls](exchange.json) · [Two-centre derivation](OBSERVER.md) · [Record decoder](ball.py) · [Inferred quantities and predictions](ball.json) · [Causal order](CAUSAL.md)

## What the receivers have in common

On the 195-commit settlement, the working clock intervals are 159–195. The exchanges mark the following **ends** of local acquisition intervals. An emission after a mark drives the next opening. On the matched shorter [Pair](records/pair/) experiment the working ages are the repair counts.

| Working age | 5 | 9 | 13 | 17 | 21 | 25 | 29 | 33 | 37 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Duplex repair count | 163 | 167 | 171 | 175 | 179 | 183 | 187 | 191 | 195 |
| Home at the event | 0 | 15 | 0 | 15 | 0 | 15 | 0 | 15 | 0 |
| Duplex outgoing sign | + | − | − | + | + | + | − | + | — |
| Pair outgoing sign | − | − | + | − | + | − | + | + | — |

The [instrument](exchange.py) uses the parity of a local free-X count, recorded on that working entry. The signed differential drive has magnitude 2¹⁸. Each receiver subtracts its own launches and the tails following **its own** earlier detections. The subtraction uses supplied response templates measured in the [earlier Arc pilot](../unison/round_screen/crests.json). Each uses its own two rate reports and fires at absolute residual 2¹⁴, with no access to the remote launch times. All sixteen signs match. Limiting the short exchange to k transmissions for k=0 to 7 produces exactly the corresponding k detections on complete new settlements with unchanged lab readings and allocations. A count-only schedule cannot by itself predict the received signs.

The four-count interval dates **actuation**. A second listener resolves the sign after three. On Reach a different trigger also takes three. A measured crest gives a different calibration again. These are distinct receipt questions. The [order calculation](CAUSAL.md) labels the comparable events. In each settlement the [enrollment check](consensus.py) reconstructs every one of the 1,280 local seals from the shortest paths of the delivered headers, the same packet digest and each receiver's terminal sign. [All seals](consensus.json) agree, with different seal ages 237–243 on Duplex and 79–85 on Pair. This verifies the protocol's common public record. It does not identify private terminal signs with shared facts.

## One origin per observer

The elementary observation is the fresh spin frequency at each age. The [phase calibration](EXPANSION.md) estimates b and the phase origin from **only bins 1 and 5** of the common test-wave readings at the launch end. The angular conversion per entry is supplied. Both observers can recover the calibration after delivery. It gives b=0.9999941 and T at release −1.098606. No later transit, late clock reading or endpoint correction enters this calibration. It fixes a shared convention for the two reported clocks on this homogeneous preparation. It is not a universal origin.

For home i at age k, add its measured free-spin increments multiplied by b/5 to that origin. Denote this reading by Tᵢ(k). At each turn the sender computes

    t = (T_return + T_send)/2,     ρ = (T_return − T_send)/2,     x = tanh ρ.

The first two numbers are radar time and optical radar distance in radius units. In the de Sitter reading x is the areal radius divided by the horizon radius. The observer assigns itself x=0. The shared baseline defines a direction toward the other home. It does not determine the choice of both transverse axes. Given a comoving angular separation D, transform the assigned event to the partner's chart by the [change of origin](OBSERVER.md). The partner should record x′=0 there and its own measured T at reflection. That is a test on a different instrument.

| Duplex radar observer | Reflection ages | Assigned x using that observer's own counts |
| --- | --- | --- |
| 0 | 9, 17, 25, 33 | 0.260, 0.252, 0.298, 0.531 |
| 15 | 13, 21, 29 | 0.230, 0.287, 0.370 |

In equal eight-entry windows the free-Y detector at 0 recorded 1,356 pluses in 2,048 trials on the first trip and 1,695 on the last. Home 15 recorded 1,320 and 1,510. Y trials are independent of the X parities used to select messages. Under a fixed independent Y probability, two-sided Fisher tests on the first and last windows at both homes in both runs give p below 5·10⁻⁷ after multiplying by four. This exploratory check resolves a changing **observed transition**. A fixed optical delay with changing instruments remains compatible.

## Forecasts across the two frames

Convert T to η=2 atan(exp T). With a calibrated comoving link the next station should read log tan((η+D)/2). Calibrate D as half the optical width of the **first** round trip at 0. Withhold the next six legs. The constant-duration comparator uses half the first elapsed time. For an independent angular estimate use the sub-entry interpolated peak difference from the pulse before this exchange. The [range calibration](RANGE.md) gives D=0.23207 radians. Both peak measurements used here precede age 1. A second comparison uses the supplied dipole midpoint angle 0.23295. The first 158 field entries match Reach exactly.

| Experiment and reader | D from first trip | Held arrival RMS | Constant duration RMS | Held time RMS at partner origin | Held radius RMS at partner origin |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pair, own clocks | 0.25456 | 0.04663 | 0.21485 | 0.03181 | 0.01662 |
| Duplex, own clocks | 0.24264 | 0.02816 | 0.20430 | 0.01859 | 0.01521 |
| Pair, separate pools | 0.24534 | 0.00667 | 0.21292 | 0.00529 | 0.00141 |
| Duplex, separate pools | 0.24643 | 0.00299 | 0.21386 | 0.00171 | 0.00104 |

The last two columns use the six later overlapping radar triples. The pools give each station 639 distinct other homes with a common clock preparation, even or odd, excluding both broadcasters. The two timing samples are disjoint. These are descriptive residuals. The [per-clock cumulative counting envelopes](ball.json) use [the spin uncertainty calculation](TRIPS.md) with 95% coverage per reader conditional on calibration. They do not cover timing conventions, spatial metric or choice of a prompt reply. Using the prior crest rather than the first trip gives Duplex arrival RMS 0.03354 locally and 0.02999 in separate pools. The latter discrepancy is large compared to the same-trigger calibration. Assigning four entries to each leg gets all eight **counts** exactly. Neither slope nor proper-time interpretation follows from a fitted lag.

## What grows in this account

In the proposed chart the largest areal radius an observer could have surveyed by a prompt round trip since release is tanh((T_now−T_release)/2) in units of its horizon. At 37 the two local Duplex envelopes reach 0.9261 and 0.9269. These are bounds on a possible survey. The largest sampled x in the table is 0.531. One measured baseline does not populate that ball.

The inferred closed-slice scale cosh T initially **contracts** from 1.67 to about 1 at age 15. It then rises to 4.40 at home 0 by the last record. The later echo ranges grow on each local clock. Nothing here shows expansion throughout the entire history. The inferred horizon in these units stays fixed. The [earlier pulse](RANGE.md) separately measures growth of the covered part of the screen. None of these definitions uses a global event scheduler as physical time.

## Two field channels on this same observer history

Before any pulse, the 96-entry record through degree one gives the numerical total variation bound 0.00645 on 1,152 projected field reports. The first pulse is in opening 97. Fit the rate and closing-pin responses on its first 64 entries, before either observer starts sending differential probes. Under the [ordered quiet Gaussian interpretation](../unison/round_screen/READINGS.md), the [two-reading lemma](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1043) and the [round transfer](../unison/round_screen/LATITUDE.md) assign the square and fourth channels to the equatorial value and normal derivative. The largest relative adjacent-line strength discrepancies are 0.3473% and 0.3609% with the assignments exchanged. The response does not uniquely determine the quiet covariance. The [separate fluctuation check](OPTICAL.md) has an unusually low score on this allocation. The strong pulses do not inherit the quiet probability guarantee.

From the measured response, prior crest angle and two **local** spin clocks, [the decoder](ball.py) computes the filtered pair readings for all eight legs at (0°,30°), (30°,30°) and (30°,−30°) latitudes using [the optical filter of width one](../unison/round_screen/BULK.md). The largest absolute discrepancy from the predicted ideal sum through degree four is 0.000976 in its normalized units, including the detector swap. The ideal omitted tail reaches 0.01805. The final two projections differ by 0.0398–0.3865 in magnitude. Removing the odd line would erase that difference. **These are predictions for additional readings.** The two stations did not record those off-equator correlations.

A deliberately less discriminating [third-epoch test](sky.py) assigns six directions from the normalized first line, assumes the Chebyshev descendants, and predicts a chord at another epoch. The Duplex held error with wave gain is 0.00165%, yet the cross and norm defects are nonzero. Doubling every closing-pin power changes this normalized matrix by only 2.3·10⁻¹⁶ while making the maximum higher coefficient error about 60. This control shows why that small chord error tests the time conversion under an assumed continuation. It cannot establish the missing direction. The [common scalar proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1995) still requires a matched scalar gain across centres, dilation comparisons and a common clock and length unit.

## Finite two-ended policy

[Exact trigger replay](finite.py) · [Budget](finite.json). Apply the [finite Arc argument](../unison/round_screen/SERIES_MEMORY.md) to these instruments. Each home sends at most four signed pairs. Including the first polar stimulus bounds the amplitude sum by 17·2¹⁸. For a cap of 256, at most (2·256+1)⁸ fixed schedules cover all signs, times and unused slots, including false alarms. The schedule bound conditions on the allocation and uses the same sharp trial protocol on both sides. Between policies the first changed decision requires landing within 2⁻⁴⁸ of one of two signed thresholds at one of two stations. Conditional on the past, fresh independent pointer noise in a difference has variance 3 and density below 1/4. This costs at most 512·2⁻⁴⁸ by union bound. On the recorded paths exact midpoint replay gives the same decisions with a margin above 5,800 reading units. Including reset and tail costs, 54 field qubits per corner suffice for a probability error below 1.82·10⁻¹² against the ideal instrument with the same binned reports. This excludes synthesis errors and any guarantee of a stop before timeout.
