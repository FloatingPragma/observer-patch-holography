# Can local clocks predict the destination of a signal?

Duet Rate is an experimental modification of [Duet Paid](../duet_paid/README.md) on the twenty-home sphere. The final law remains open. **[A single exchange](#measuring-the-rest-term) separates two positive rest terms from a control.** The measurements refer to settings of one apparatus. No stable species, electron, inertial recoil, proper time or gravitational field has been identified. No OpenWave standing changes.

[Flight plan](PLAN.md) · [Local plan](LOCAL_PLAN.md) · [Field calculation and clock obstruction](FIELD.md) · [Replay](#replay)

## 1 · Substrate

Give the hand the same local price as the signal. Each home averages its spare reserve and the cost it sees on its incident links. On each offer use the resulting price in the Duet comparison. Keep the floor, budget, cancellation, work and phase detectors, and reserve payments. [The implementation](execute.py) applies the new price to every offer. The choice enforces equal scaling for a fixed hand level and the signal coefficient. The distribution of arrivals across twenty receivers still has to be predicted.

In four preparations cancel a vacancy and double at A (0–1) or B (12–13). Deliver the two released halves to A or B. Write the two choices in order, as in [the original Duet preparation](../../openwave/energy_clock/PREPARE.md). In A2 and B2 give the two named homes two halves each without a written edge. In two further settings give four randomly drawn homes one half each, raising the first to sixteen in the strong setting. Home 5 supplies an extra launch half throughout.

On each release 5 debits the half. The twelve pentagons each ask their five members once. They record ready marks and waits. The pentagons are stable, so even a unanimous reply spends nothing. Run the occupied memory for 1,536 exchanges from 5 and read its home and slot. The receiver pays the half back along ordinary contacts, retaining all retries. Publish and check the balances before repeating. The hands stay in the upper sector. The holder and payments may change, but each repeat starts with the same prices. Each distinct input uses the full iterated transition. Matching inputs share probabilities and get fresh draws.

## 2a · Observer measurements and effective fields

### Measuring the rest term

At one home distribute the spare half into the five slots and run just one exchange. A crossing hands the half to a neighbour, who pays it back. Both types of idle return restore it directly. The [local experiment](local.py) records all three possibilities and the receiving slot. It makes 1,048,576 releases for each setting at each of four locations and preparations. The initial transfer from 5, where needed, is reversed at the end. There are 12,582,912 captures, including 32,968 crossings.

In the normalized contact dispersion let $\mu$ be the ratio of the rest term to the spatial coefficient. Among odd idle returns and crossings, the [probability of an odd return](FIELD.md#a-reading-at-one-home) is $\mu^2/(4+\mu^2)$. The local clock rate cancels. The [reader](measure.py) requires only the two counts. It receives no hand price or angle.

| Split | Odd returns | Crossings | Estimated $\mu$ | Simultaneous 99% interval |
|---:|---:|---:|---:|---:|
| 0 | 0 | 10,979 | 0 | 0–0.04829 |
| 4 | 184 | 11,011 | 0.25854 | 0.23066–0.28775 |
| 8 | 1,052 | 10,978 | 0.61912 | 0.58999–0.64897 |

The table pools by split under the predicted common ratio. The individual measurements at 5 on AA, 0 on AB and AA, and 13 on the strong setting also separate the three ranges. The [twelve individual intervals](measured.json) use a separate simultaneous 99% Clopper-Pearson calculation. The calculated ratios are 0, 0.26286 and 0.61003 to five decimals. Both positive values come from deliberately different settings. The common launch price remains one half.

## 2b · Observer comparison

### The clock survey

Home 5 sends 1,536 times per setting and split. Each of twenty homes answers 13,824 questions per setting across all three splits. The [inverse](forecast.py) receives the question addresses and answers. It gets no prices, edge readings, preparation names, paths or captures. The address convention is supplied by the [original contact book](../../openwave/calorimeter/audit.py). The observable is the full distribution of the next capture, including returns to 5.

Use the blank calibration on the upper hand sector. Invert all 160 counts with simultaneous 99% Clopper-Pearson bounds. Retain all compatible integer prices and the possibilities within the stated menu of 0, 1, 2 and 16. The point forecast uses the most likely menu value. A second forecast divides each measured fraction by that of home 5 without the menu. The comparison with earlier Duet clocks gives that alternative the actual spare reserves. Flat means the blank at every home. The mean control gives every home the spatial mean of the estimated rates.

Every menu inversion gave one compatible value, and all 160 match the independent ledger audit. Removing the menu leaves 159 unique integer answers. Home 13 in the strong setting permits 15, 16 or 17. The chosen value of 16 uses the menu. The two sets of four addresses drawn for the extra preparations were 1, 3, 15, 16 and 3, 6, 9, 13 respectively.

### How much work do the clocks see?

On a settled single-load sphere, let $Q$ count the reserve above the floor plus the squared edge work in halves. Each edge contributes once at each end. The [ready probability](FIELD.md#1--substrate) on the upper hand gives an exact sum rule for the twenty homes,

$$
Q=\sum_i(a_i+w_i)=-64\sum_i\log(p_i/p_{\rm blank}).
$$

This is a secondary analysis. The [reader](weigh.py) takes only the answer masks, the address book and the supplied upper blank calibration. At each home it keeps **every** nonnegative integer for which both binomial tails reach $0.01/320$. It adds the endpoints of those ranges. The same simultaneous 99% coverage as in the clock survey applies. No menu or opening prices enter this inversion.

The [results](weight.json) give exactly four halves in the first seven preparations. The strong preparation allows 18 through 20. The independent ledger gives four and nineteen respectively. The integer assumption matters. Direct substitution of the observed proportions, before imposing it, gives totals from 3.40 to 4.99 in the first seven.

Each release also holds one half in the occupied memory at the moment of this survey. The first seven intervals exclude the total of five that would include it. The strong interval permits both nineteen and twenty. The price rule omits the occupied memory algebraically. Debiting a half lowers the sum by one and depositing it restores the sum at any receiver. The [gate check](test_weight.py) covers every possible receiver. This is a measurement of stored work. It also exposes a missing contribution if that reading is used as the source for gravity.

### Predicting the capture

The [36,864 flights](results.json) involved 117,063 ordinary return payments and 8,675 waits on those payments. Compare the log probability assigned to each observed home. The table gives the sum of log probabilities relative to the forecast with the true combined local prices. A higher number is better. The first column holds out all destinations but uses the complete clock survey. It includes all splits.

| Input to the propagation calculation | All flights, nats | Last 12,288 from earlier clocks, nats |
|---|---:|---:|
| Most likely prices within the menu | 0.00 | 0.00 |
| Direct ratios of ready counts to home 5 | −239.36 | −155.61 |
| Original reserve rule with revealed reserves | −2,254.89 | |
| Blank everywhere | −5,369.99 | −1,355.61 |
| Spatial mean of the menu rates | −6,336.66 | −1,791.74 |
| Spatial mean of the direct ratios | −6,539.67 | −1,764.91 |

The last column is an additional chronological test. Read only the first two blocks of questions at each setting, then predict the third block, split eight. The earlier records give the same menu choices. Even without the menu, direct ratios beat the blank in all eight preparations. They gain 1,200.00 nats overall. The revealed-reserve comparison uses a different input and is reported only for the full experiment.

In the complete survey direct ratios beat the blank in all 24 panels. The reserve rule ties the true prices on AA and BB, as expected from the equal contributions there. It loses on the other six settings. These scores compare distributions within the specified experiment. They do not measure a percentage of individual addresses predicted correctly.

### Does the one-exchange detector predict a long flight?

Freeze the measured pooled ratios and the contact calibration. Use the menu clock reconstruction in the [field recurrence](FIELD.md#what-follows-for-a-later-reading) to forecast arrivals 1,536 operations later. Use no arrival data to estimate any coefficient. This is a retrospective comparison on separate samples. Scores give the gain of the measured coefficient over each alternative. Each row has 12,288 outcomes.

| Split | Zero term, nats | Swapped positive terms, nats | Exact apparatus setting, nats |
|---:|---:|---:|---:|
| 0 | 0.00 | 0.00 | 0.00 |
| 4 | 1,979.65 | 16,358.57 | −45.95 |
| 8 | 12,511.11 | 14,279.33 | −260.39 |

Both measured positive terms beat zero and the reversed assignment in all eight preparations. The exact instrument values do better in aggregate. The uncertainty of the local estimate matters after many operations. These are scores for the estimates, with no claim that every point of the confidence sets gives the same ranking.

### What these readings cannot settle

AA and A2 have different reserves and different writing. At every home the sum is identical. The same holds for BB and B2, and for AB and BA. The hypotheses give exactly the same clock and capture distributions within each pair. The opening records can distinguish them. Those records stay outside the inverse.

A variable local response on a contact network gives every reading here. It remains tied with a geometric interpretation. [The source calculation](FIELD.md#the-local-source-response) shows how the frequencies change when local work is added, including on an uneven profile. Changing the split at fixed debit produces no change in the price presented to another clock during the flight. There is no demonstrated coupling of the signal's own rest term back to geometry.

The survey compares marks per supplied question. The field relation uses a finite difference of amplitudes. Replacing it by a linear count of phase cycles would give different rates for the two settings, [even on a uniform profile](FIELD.md#why-exact-proper-time-is-still-open). Time between independently matched events along a moving observer's route remains open.

## Replay

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_rate.execute
python -B -m model.candidate_laws.duet.experiments.duet_rate.forecast
python -B -m model.candidate_laws.duet.experiments.duet_rate.weigh
python -B -m model.candidate_laws.duet.experiments.duet_rate.local
python -B -m model.candidate_laws.duet.experiments.duet_rate.measure
python -B -W error -m pytest -q -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_paid model/candidate_laws/duet/experiments/duet_rate
~~~

Each flight stores twelve masks in face order, the capture home, slot and repayment packets. Bit zero belongs to the lowest address on the face. The local record stores every capture as one byte, five times the address plus the slot, in a base64 string. A list of ordinary return packets follows in crossing order. Every opening keeps its initial prices and any preparation contacts. The readers verify closure independently. The [tests](test_rate.py) compare direct exchange with a projected spectral solution and with the second-order field recurrence.

SHA-256 of the decompressed bytes

- [Flights](records.json.gz) — `f40501bcf76cc3eb87da750c2276220525941812475a794356e77360cdd2cfa6`
- [One exchange](local.json.gz) — `a5605625a4cdca5a90264c30fb0d1adba69f18d8138792e77d60f6b019e3448f`
