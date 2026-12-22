# Can clocks weigh a travelling signal?

**The clocks find the missing half. Its amount fails a test for rest energy.** Duet Transit changes the local comparison in [Duet Rate](../duet_rate/README.md) on the twenty-home sphere. It is an experiment with a supplied apparatus. The final law remains open. No OpenWave standing changes.

[Flight plan](PLAN.md) · [Continuous inverse](BANDS_PLAN.md) · [Independent test](REST_PLAN.md) · [Calculation](INFERENCE.md) · [Replay](#replay)

## 1 · Substrate

Home 5 starts with a spare half of work on a settled sphere with single loads, blank links and upper hands. The sum in halves is 121 including the reserve floor of six per home. Follow a payment until it returns to 5. At every stop choose a neighbour uniformly and retry there through every refusal. The [2,048 returns](walks.json.gz) take 42,312 payments and 2,737 waits. Give the reader only the sets of other homes visited on each excursion, the twenty names and a contact limit of three per home. [The visit argument for Duet](../../openwave/radar/FORCED.md) forces 26 contacts after 1,105 returns and [all 30](map.json) after 1,106. The ordered receipts agree with the resulting graph.

Continue with this half. Before each launch survey all twenty homes. Debit 5, run the five slots of Duet Rate, survey again, then continue or reverse. Collect the signal at one home and measure its sign there. That home gets the half and pays it back to 5 by the shortest route, breaking ties by lowest address. Keep every wait. Check the balance and publish before repeating. The flights take another 27,581 payments and 1,796 waits. A fresh resting preparation uses 69,088 payments and 4,504 waits.

In Duet Rate a clock misses the half while it travels. [Duet Transit](flight.py) gives the occupied slots at a home the same readiness comparison as a half in its reserve. A ready mark or a wait acts on the entire wave. The operation retains the relative phase of a ready reply. A survey asks the five members of each pentagon in turn, repeating full sweeps. Here even a unanimous reply leaves the pentagon stable. The [calculation](INFERENCE.md) explains when the comparisons commute and the [tests](test_transit.py) check every answer pattern against the native operation. The rule here covers one occupied memory, upper hands and prescribed bookings with no other payments in flight.

## 2a · Observer measurements and effective fields

Home 5 launches locally. Use three settings, two intervals of 256 or 1,536 exchanges and two survey sizes of 24 or 192 answers per home. Each combination has 1,024 continuing flights and 1,024 echoes. A further 384 reversals with no survey in flight all return to 5 with positive sign. Exchange counts specify the apparatus. They have no independent duration calibration.

The twenty homes compare their [clock marks](marks.bin.gz). From the two stationary rates and the moving total they [estimate](results.json) **1.033 halves** in flight with a simultaneous 99% interval of 0.773 to 1.307 rounded outwards. All six larger surveys separately include one and exclude zero and two. The smaller surveys admit all three amounts.

The spatial pattern of marks also gives information about the rest term $\mu$ in units of the contact coefficient. The [reader](bands.py) knows the recovered graph, the launch, the exchange counts, the grouping, the two instrument rates and the contact coefficient. It gets neither the three setting values nor the final detectors. The analysis searches the whole positive quadrant of idle amplitudes. It follows the original comparison of known settings and uses the same data.

In a [fresh preparation](rest.py) distribute the launch uniformly over the homes. Measure the sign after each of six delays, 1,536 trials each. The sign alone retains two phase branches. The clock marks from the localized flights distinguish them. Conversely the sign removes a second interval near 0.07 on the control. The last column uses only the new clock counts.

| Setting revealed afterwards | [Moving marks alone](bands.json), $\mu$ | [With resting sign](comparison.json), $\mu$ | Resting source in halves |
| --- | --- | --- | --- |
| 0 | 0–0.0151 or 0.0624–0.0822 | 0–0.00134 | 0.663–1.301 |
| 4 | 0.2513–0.2790 | 0.26209–0.26374 | 0.701–1.329 |
| 8 | 0.6006–0.6341 | 0.60877–0.61042 | 0.713–1.351 |

These are outward roundings. Under the declared instruments and independent draws the two families of 99% intervals give at least 98% joint coverage, subject to numerical evaluation of the continuous bounds. Even ignoring the control, setting 4 requires at least 2.65 halves per unit of $\mu$ and setting 8 at most 2.22. **No common nonnegative conversion works.** The same exclusion holds for phase per exchange. [The proof](INFERENCE.md) also explains why the source stays fixed for any normalized flight in this sector.

## 2b · Observer comparison

After the first 1,024 surveys, predict the fraction of later echoes that return to 5 with positive sign. Three forecasts use the recovered graph with the nominal instrument, the graph with rates inferred from earlier payments, or just two halves of the earlier clock surveys with the supplied phase convention. All three fall in the simultaneous 99% return intervals on all twelve panels. Complete loss of coherence between homes and a perfect undisturbed return each miss all twelve. Omitting the relative phase also fits all twelve mean intervals.

The intermediate replies alone have exactly the distribution of a random classical location. They leave this alternative tied. The subsequent [addresses and signs](flights.json.gz) give a separate test. Conditioning the echo on each set of marks gains 308.6 natural log units over predicting the correct average. On continuing flights the home forecasts gain 946.1 over ignoring the individual marks and 4,837.6 over removing coherence between homes. [Panel scores](results.json) include losses. These comparisons concern the specified alternatives.

A supplied setting with a measurable rest term and a fixed transferable payment still permits an ordinary medium with a position dependent response. The experiment establishes neither proper time nor a metric, gravitational attraction, a stable particle species or an electron mass.

## Replay

From the repository root with the model dependencies, run the readers in order. They verify the saved results. For a fresh execution insert `flight` before `audit` and `rest` before `compare`. The generators refuse to overwrite a different journal.

```sh
python -m model.candidate_laws.duet.experiments.duet_transit.walk
python -m model.candidate_laws.duet.experiments.duet_transit.audit
python -m model.candidate_laws.duet.experiments.duet_transit.bands
python -m model.candidate_laws.duet.experiments.duet_transit.compare
python -m pytest -q model/candidate_laws/duet/experiments/duet_transit
```

The [map](map.json), [flights](results.json) and [rest comparison](comparison.json) give SHA-256 digests of the uncompressed records. The flight bits are in panel, trial, survey, home and reply order, high bit first. The stationary survey precedes the active one. Each panel in the address file gives its settings, digest of that block of bits and all capture and payment records. Each resting block keeps its delay, bit digest, base64 counts as unsigned bytes in trial, survey and home order, and all captures and payments. The seeds and bookings are in the plans above. Windows and Linux executions agreed on all four uncompressed journals.
