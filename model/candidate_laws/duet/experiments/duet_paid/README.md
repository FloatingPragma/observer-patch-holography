# Can another observer spend the work in a signal?

**In 19,150 of 24,576 flights, a different home with no spare reserve receives a half and spends it. Randomly changing the payee changes where the next signal arrives.** Duet Paid adds a work-carrying memory to [Duet](../../README.md) on the 20-home sphere. The original law has no such service. The final law remains open.

The price of an occupation is a design choice. All three signals cost the same. A [local conservation argument](THEORY.md) explains why allowing a more general balance at each home still cannot give variable motion energy. The [payment meter](METER.md) tests what an added comparison can measure. No experiment here establishes mechanical recoil, a proper clock, gravity or electron identity. No OpenWave standing changes.

[Plan](PLAN.md) · [Local operations](release.py) · [Journals](journals.json.gz) · [Independent response](predict.py) · [Audit](read.py) · [Results](results.json)

## 1 · What gets paid?

Use [the four preparations](../../openwave/energy_clock/PREPARE.md) of Bernhard Mueller with a spare half at 5. A is 0–1 and B is 12–13. The first letter names the edge of cancellation. The second names the contact where its two spare halves finish. Every opening executes the calibrated strict operation and all nine subsequent reserve requests. Keep all work outcomes and all waits. Consent, stability and publication are checked before the first release. There are 2,048 openings per arm and 5,349 preparation retries in total.

At emission debit the sender one half. Add one occupied five-slot memory to the closed account. It is the only one in flight. At each home the detector setting reads the reserve above the floor plus half the incident squared edge cost. The previous debit is included. Each home reflects its slots and exchanges three with neighbours. The stop after 96 groups of sixteen completions is supplied. Capture measures every slot, including the two idle slots. One home collects the half. The next comparison is an ordinary Duet reserve request from there to a neighbour chosen by an independent fair coin. Retry it through refusals and publish the payment before the next flight. No other offer competes during a service. This is a controlled comparison.

First 5 sends the extra half. Then each endpoint of the paid contact sends a half, lower numbered home first. The halves are fungible. Once two have met, the receipt alone cannot tell which left next. The first setting compares equal readiness prices. Later settings use one of two splits, chosen with a new fair coin. No trial is selected for reaching a particular home or returning quickly.

## 2a · What the receivers could spend

| Price split | Flights | Received away from sender | Different receiver at floor | Waits on payment |
|---:|---:|---:|---:|---:|
| 0 | 8,192 | 8,058 | 7,200 | 739 |
| 4 | 8,274 | 7,931 | 6,888 | 719 |
| 8 | 8,110 | 5,614 | 5,062 | 763 |

All 24,576 outgoing payments completed. The total is always 125 halves, including the 120 at the reserve floor. There are 21,893 captures at the floor including returns to the sender. On 20,153 of these, the first offer already paid. With both participants ready the uncredited ordinary gate pays nothing at the floor. The [control](test_paid.py) checks this on every direction of every contact and every available partner price. A home that could already pay before capture is excluded from the new buying power count.

From the post-credit prices, the conditional first-approval probabilities sum to 22,549.74. The observed count is 22,535. Summed conditional variance is 1,854.96. Among the 2,683 cases where payment was already possible, including the credit gains 17.16 nats over ignoring it in the first approval probability. This is price sensitivity of the ordinary gate.

## 2b · Does payment feed back into the next signal?

The first flight has identical probabilities for AB and BA. The total price profiles after emission agree home by home. The [ordinary repayment comparison](../../openwave/energy_clock/ECHO.md) can distinguish them. Conversely the original passive comparison cannot separate AA from BA at fixed reserves. Here the local detector also uses signed edges. Changing the writing while keeping the reserve positions fixed loses 253.17 nats on the four first-flight panels together. Ignoring the edges costs 464.91 nats. The accounts make different predictions because they read different local quantities.

For subsequent flights reconstruct the proposed local settings from delivered receipts. Hold back the entire next capture. Predict where it will occur by [projecting the service onto the contact graph](THEORY.md#2a--what-the-receiving-homes-can-predict). Include every receiver. Compare the logarithmic probability assigned to the actual answer with that from each alternative.

| Alternative for the preceding half | Second flight gain in nats | Third flight gain in nats |
|---|---:|---:|
| Pay the other eligible neighbour | 297.63 | 326.81 |
| Leave the half at capture | 255.05 | 266.53 |
| Leave it with the sender | 235.36 | 312.10 |
| Average both possible payees | 78.54 | 83.74 |

Each column covers 8,192 new readings. The last line has a [direct randomization test](THEORY.md#2b--testing-whether-the-payment-matters). Under the hypothesis that changing the preceding payee coin cannot influence the next destination, a log product at least 75 has probability at most $\exp(-75)$ for each column. Both exceed that level. We combined all settings in each column. Erasing coherence at every exchange loses more than 16,000 nats in each of the three flights.

The apparatus reads the changed prices directly. The payment does not have to produce a force or a change of geometry to explain these observations. The tests concern a funded response on a finite contact network.

## Replay

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_paid.release
python -B -m model.candidate_laws.duet.experiments.duet_paid.read
python -B -m model.candidate_laws.duet.experiments.duet_paid.meter
python -B -m model.candidate_laws.duet.experiments.duet_paid.weigh
python -B -m model.candidate_laws.duet.experiments.duet_paid.delays
python -B -m model.candidate_laws.duet.experiments.duet_paid.resolve
python -B -m model.candidate_laws.duet.experiments.duet_paid.clocks
python -B -W error -m pytest -q -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_paid
~~~

Each journal row gives the preparation arm, trial number, opening packets and three sets of receipts. A native packet keeps the offer, both addresses, both loads and prices and the signed reading in address order before and after, plus every reply on the intervening attempts. A flight adds the emitting address and price, split, collecting home and slot, price before capture, independent payee bit and ordinary payment. The gate sequence has 1,488 distinct deterministic inputs. The [execution](release.py) reuses the fully iterated probability vector only for identical input prices, sender and split. Each detector draw and each native contact uses the individual release. The reader gets the independent address book from an [ordinary Duet archive](../../openwave/calorimeter/audit.py).

The SHA-256 of the decompressed journal is `70d9cbf53fc0d700a09ee8241860d3dcb2402d2eff687b21bbaf5ad4c5a92008`. The Windows and Linux runs match exactly. Comparisons of calculated probabilities and scores allow floating point rounding.
