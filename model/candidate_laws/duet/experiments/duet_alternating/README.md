# Can a clock read a source and predict what the next signal will do?

**The clock distinguishes two positive rest terms at both background prices. Its reading improves the forecast of a second signal. A stationary source still has no distant clock effect.** Duet Alternating is a proposed change to the memory on a twenty-home Duet sphere. The final law remains open. These are measurements of supplied settings. The experiment identifies no particle species, electron mass, independent proper time or gravitational field. No OpenWave standing changes.

[Plan](PLAN.md) · [Source and proof](SOURCE.md) · [Delay analysis](INVERSE_PLAN.md) · [Repetition](REPEAT_PLAN.md) · [Paid returns](RETURNS.md) · [Replay](#replay)

### Which change mattered?

| Experiment | Observation | Remaining alternative |
| --- | --- | --- |
| [Duet Paid](../duet_paid/README.md) | The receiver spends a half. Changing the payee changes later arrivals. | A fixed payment and a frequency sensitive switch suffice. |
| [Duet Rate](../duet_rate/README.md) | Earlier clock answers predict arrivals. An odd return and a crossing measure a local rest coefficient. | The clock misses the booked half. Two phase clocks have different rate conversions. |
| [Duet Transit](../duet_transit/README.md) | A clock sees the travelling half. Its total fails proportionality to both the phase and the rest term. | Counting an occupation gives the same amount at every setting. |
| Duet Alternating | The price responds to a change in the measured sign. Its mean measures a conserved quantity with a finite error bound. | A local change of propagation at the collector still explains the probe. |

Each experiment executes its own rule. No measurement from another law fills a gap in these records.

## 1 · Substrate

[The experiment](run.py) starts with twenty single loads, blank links and upper hands. Give each home zero or sixteen spare halves and give 5 two more. Home 5 books one half for a source and one for a probe. The total including the floor and both bookings is 122 or 442 halves. The source starts in a positive local direction with either a uniform spatial profile or the first nonconstant standing pattern. The same [contact rotations](../duet_paid/meter.py) prepare both. Use splits 0, 4 and 8.

Read either the exchange sign on a contact or the local reflection sign at a home. A stopping lottery independent of the source selects which sign and when. A change from the launch sign puts one half into the local price of the collecting home. Agreement leaves that booking uncharged. This switch is a design choice. All captures keep their funded half in either case.

The collector counts its ready replies while holding the source. Keep its sign for a later check. Home 5 now sends the second signal at split zero for 1,536 exchanges from the same address each time. The only input from the source is the local price where it was collected. Deposit each booked half at its destination. Both return by ordinary shortest payments with all refusals retained. Check the balance and publish. The twelve panels use 16,384 releases each. The [receipts](receipts.json.gz) include 1,268,380 transfers, 537,190 waits and all 22 stops that exceeded the cap.

## 2a · Observer measurements and effective fields

A stationary calibration at home 5 gives the two rates with and without a reserve half at each background. A stable face can ask the same question repeatedly without releasing work or rotating an upper ray. A single count register records ready replies in 524,288 questions to the collecting home. This is a supplied high resolution detector. The midpoint between calibration rates classifies 2,086 of the 196,608 held sources as charged. After forecasting the second captures, the reader finds no disagreement with the separately recorded signs.

[The sign calculation](SOURCE.md) gives a positive effect conserved under free exchange at fixed prices. For one phase $\omega$ the average charge probability is within $1/8193$ of $\pi|\sin(\omega/2)|/4$. The same stopping rule works for every phase. This relation measures the finite difference frequency. It leaves the booked amount unchanged.

| Background | Split | Charged at rest | Charged on the standing pattern | Rest term from count | With recorded stops |
| --- | --- | ---: | ---: | --- | --- |
| 0 | 0 | 0 | 269 | 0–0.032 | 0–0.024 |
| 0 | 4 | 100 | 253 | 0.192–0.411 | 0.240–0.298 |
| 0 | 8 | 211 | 390 | 0.462–0.7731 | 0.592–0.633 |
| 16 | 0 | 0 | 176 | 0–0.041 | 0–0.041 |
| 16 | 4 | 68 | 187 | 0.153–0.387 | 0.236–0.290 |
| 16 | 8 | 157 | 275 | 0.422–0.769 | 0.566–0.654 |

The [count](results.json) and [stop](inverse.json) bounds use simultaneous 99% coverage under the stated instruments, subject to numerical evaluation. The table gives outward envelopes in normalized contact units. The [inverse](inverse.py) retains every branch. Subtracting the squared reading of the standing control from each squared standing reading also excludes zero for split eight at both backgrounds. That test alone leaves zero possible at split four.

The ordinary ready rate ratio of the two backgrounds lies between 0.77837 and 0.77930. All five informative ratios from the signal permit this whole interval. Their joint constraint alone is much broader, about 0.715 to 0.815. A common conversion of these stationary responses is predicted in the ideal limit. The rates are per question. They cannot establish the duration of a question or the amount of time accumulated by a moving clock.

### The unusually high count

At split eight on the first standing pattern at zero background the detector gave 390 charges against a prediction of 328.21. The exploratory exact two-sided binomial probability is 0.000814, or 0.00977 after multiplying by twelve. This is a discrepancy worth retaining even though the count interval with its specified share of the error budget includes the prediction.

[Checking every delay](repeat.py) against the independent projected solution gives agreement within $2\,10^{-11}$. Given the stops actually drawn, the expected count rises to 358.52. Convolving the binomial probabilities at those stops gives a doubled smaller tail of 0.0203. The [single fresh repetition](repeat.json) gave 319 against the same 328.21 forecast, or 327.99 given its stops. Its conditional tail is 0.510. Neither the repetition nor the conditional calculation replaces the original result. Both diagnostics followed selection of the largest count deviation.

## 2b · Observer comparison

In the [clock transfer test](TICKS.md) each participant's own ready ticks through payment estimate the other participant's rate. All four held refund totals agree. The inferred common ratio across backgrounds lies between 0.7665 and 0.7859 under independent replies. Counting the occasions when both waited distinguishes a competing account with the same tick sequences.

The contact calibration is a supplied list of pairs from the [Duet address book](../../openwave/calorimeter/audit.py). Only the adjacency enters. As a separate check, [the outward transfers](test_return.py) in the new return experiment recover every one of those thirty pairs without using any scheduled refund.

The [reader](read.py) knows the collector address, its clock count, the background, the calibrated contact book and the probe preparation. It gets neither the sign nor the source split for the forecast. At the observed destinations the summed log probability improves by 37.38 natural log units over always leaving the booking uncharged and 4,312.65 over charging every booking. On the charged trials it gains 31.19 over putting a charge at a uniformly unknown home. It loses 1.91 to the uncharged alternative in the resting split-four panel at zero background. All scores are in [the results](results.json). In the separate repetition it gains 4.12 over the uncharged alternative.

**The price change is confined to one home.** It gives zero outward sum across any cut containing that home and its neighbours. [A separate funded return](RETURNS.md) produces a different reading. All fifteen distant homes other than the stop resolve a deficit accumulated while the payment visits them. The predicted mean obeys a discrete Poisson equation with source 17 and stop 5. Ordinary transport with that stopping rule explains the result completely. No independent gravitational interpretation follows.

## Replay

From the repository root with model dependencies run the readers. The tests include full sign operators on nonuniform prices, all prescribed delays and every possible probe price.

~~~sh
python -m model.candidate_laws.duet.experiments.duet_alternating.read
python -m model.candidate_laws.duet.experiments.duet_alternating.inverse
python -m model.candidate_laws.duet.experiments.duet_alternating.potential
python -m pytest -q model/candidate_laws/duet/experiments/duet_alternating
~~~

For a fresh execution run `run`, `repeat` and `returns` as modules in the same package before the readers. The generators reject any difference in a saved uncompressed journal. The result files give their SHA-256 digests. The main journal holds calibration counts, then panels in background, split and spatial order. Each panel gives the three settings and five base64 arrays. These contain the stop (little-endian unsigned 16-bit, zero on timeout), address plus twenty for a changed sign (byte), ready count (little-endian unsigned 32-bit), probe home (byte) and replies on the two ordinary returns (bytes). The two ready bits are in increasing address order, the first in the high bit of the pair. Three closes a hop. Ties on the shortest route go to the lowest address. The [repeat](repeat.json.gz) holds one panel. The separate [returns](returns.json.gz) give the original digest, bank, twenty totals, digest of the ordered count registers and all outward and refund hops.
