# When can a grant be spent at the opposite attachment?

A work survey at the two attachments of a 31-station guide predicted exactly **12 receipts in 1,048,576 launches** at the far end. All four campaigns returned 12. The first twelve appeared exactly 88,226 launches apart. At a later reading the work calculation and a fixed-period extrapolation disagreed by a single launch. On both mountings the buyer could spend its grant on the launch predicted by the work survey. [Registered comparisons](PLAN.md) · [Independent forecast](forecast.py) · [Observer replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=opposite-attachment)

### What the observers did

The source and receiver are twelve contacts apart at positions −6 and +6. The source launches one grant and lets ordinary repair clear. The receiver begins vacant, so the grant stops there on its first visit. Other vacancies also collect it. Reset the stocks between launches and preserve the doors left by earlier work. This makes the launch number an observable in the source laboratory. The transfer count does not date a distant observer. Preparing an empty receiver, restoring stocks, enrolling the line, and selecting the order of its doors are parts of the experiment.

The first 4,096 releases from either end reproduce every freely clearing flight in the [original intact-guide exposure](../README.md). No grant had yet reached the opposite attachment on any of those runs. Further launches give the following readings. Every one of the 48 receipt ordinals lies in its predicted one- or two-launch window. Making the central station vacant gives zero opposite receipts in all four matched campaigns.

| Mount | Source → receiver | First receipt | Twelfth receipt | Receiver's fine / coarse pilot marks on twelfth flight |
|---|---|---:|---:|---:|
| Complete Level 3 | 485 → 1323 | 22,193 | 992,679 | 12 / 4 |
| Complete Level 3 | 1323 → 485 | 29,304 | 999,790 | 16 / 6 |
| Bounded Level 202 | 195 → 1091 | 24,384 | 994,870 | 18 / 6 |
| Bounded Level 202 | 1091 → 195 | 30,142 | 1,000,628 | 14 / 5 |

On a restored twelfth crossing, a separately funded neighbour pays the receiver through a different door. Its first receipt admits the science launch. The receiver counts its pilot receipts up to the science arrival. The fine setting permits three motor issues for each available science payment and the coarse setting permits one. Removing the pilot tickets recovers every original science word. A pilot-only control runs all 25 marks without a science receipt. In a separate branch the receiver tries to buy its next job. After capture it needs one additional grant; without that launch it needs two for the same door and payee. [Level 3 books](arrivals3.json.gz) · [Level 202 books](arrivals202.json.gz)

### From the spatial work response to one spendable job

The [flat purchase](../work_ratio/README.md) prices a closed turn at every site. Its measured nearest-neighbour balance, including the return of one grant per three at a side station, gives the finite linear work response. Write G for the inverse work matrix, s for the source and t for the target. Reflection gives equal diagonal responses at the two ends. Equal and opposite endpoint drives therefore have symmetric and antisymmetric work gains E = Gtt + Gst and O = Gtt − Gst. These are static work responses. The stopped-transfer gain is

`h(s) = Gst/Gtt = (E − O)/(E + O) = 2255/198949631`.

To see how that number constrains individual receipts, assign the receiver value one and all other vacant catchers zero. The values on the reachable line are the target column of G divided by Gtt. The attached side worker has one third of its neighbour's value. At every worker its value is the mean at its three payees, an identity for a complete paid turn. If the three payments change the grant's value by a, b and c in opening order, a full turn contributes zero. The unfinished last turn contributes one of 0, a or a+b. Sum those finite lower and upper bounds only over workers the source can reach before the target. Every launch begins with value h(s) and ends with exactly zero or one. Thus the integer receipt count after N launches lies between N h(s) plus the summed lower and upper remainders. The interval width is greater than one and less than 1 + h(s). This uses no random sampling of doors. It explains why a small difference in spatial work predicts a narrow window for a real payment far away.

### A held frequency control

At fixed cadence, 2,255 more gaps of 88,226 launches would advance the reading by 198,949,630 launches. The exact work gain adds 2,255 to the forecast count after **198,949,631** launches. On the two openings with a singleton first-arrival window, this makes the predictions distinguishable. Neither of these later readings contributed to the forecast. [Forecast filed before acquisition](https://github.com/FloatingPragma/observer-patch-holography/commit/a216539820aedadc4916f40522611aa349d0fd74)

| Buyer | Launch predicted by fixed cadence | Additional grants to buy its job | Launch predicted by work | Additional grants to buy the same job |
|---|---:|---:|---:|---:|
| 1323, Level 3 | 198,971,823 | 2 | 198,971,824 | 1 |
| 195, bounded Level 202 | 198,979,772 | 2 | 198,979,773 | 1 |

The earlier receipts show a regular train on a **driven** source counter. The held readings distinguish it from a frequency-rigid train in that counter. For OW-31, the work law now predicts transfer between the two sides and a purchase on arrival. The energy required to separate a particular standing mode and its optical transition on that same preparation remain open. OW-03 requires a free material phase timed by an independent observer. [Late signed tickets and bids](late.json) · [Adjacent paired-receiver work](../paired_buyers/README.md)

### Reproduction

Run `python3 -IBS read.py` to check the forecasts, ordered paths, receipts, pilot controls, late prefix and purchase prices. With the reference NumPy environment run `python3 -IB acquire.py` and `python3 -IB late.py`. The measurement driver calls the unchanged reference `rotor.c` once per launch on the surveyed contacts. With one surplus there is at most one payer, and a vacancy ends its path. Every payee of every reached worker is present in the chart. The full signed service engine independently repeats the first and twelfth arrivals and both late distinguishing shots. The long prefixes also agree in *every directed payment total and closing door* with a single legal batched settlement in which all terminal deposits remain absorbed. [Native launch driver](counter.c) · [Acquisition](acquire.py) · [Late acquisition](late.py)

### What spectrum does the buyer actually see?

Write one for a funded launch that reaches the far attachment and zero for a miss. On each of the four openings this record has **least period D = 198,949,631 source launches**. There are M = 2,255 arrivals per period. Of the cyclic gaps, **2,254 last 88,226 launches and one lasts 88,227**. The four openings give the same power spectrum.

The [finite reconstruction](spectrum.py) checks the complete cycle. Between consecutive work-predicted windows every arrival is excluded. Carrying the doors through that batch and settling each of the one or two candidates separately fixes every hit. At D the workers’ doors all return to their own openings. Renewing the same stocks and continuing the same source therefore repeats the whole binary tape. Any shorter least period would repeat a number of times dividing both D and M. Since D = 88,226 M + 1, these counts are coprime. The gap histogram is checked independently of that divisibility argument. On the Level 202 path from 1091 to 195, the long gap runs from launch 1,794,662 to 1,882,889. The later purchase on launch 198,979,773 detects the accumulated one-launch offset. On the complete Level 3 path to 1323, the late purchase itself ends the long gap, from launch 198,883,597 to 198,971,824.

The Fourier bin k represents k cycles per D launches. Normalize power by M², so the zero-frequency component has power one. Starting immediately after the long gap, the arrivals form a finite geometric sum with step 88,226. At every nonzero bin modulo D the exact normalized power is

`P(k) = [sin(πk/D) / (M sin(π × 88,226 × k/D))]².`

| Bin on the source counter | Normalized power, rounded |
|---:|---:|
| 2,254 | 1.284 × 10⁻¹⁰ |
| 2,255 | 0.999999999577 |
| 2,256 | 1.286 × 10⁻¹⁰ |

The work bounds also give a frequency prediction without opening the individual arrival words. Relative to a uniform M-point grid, all hit-time offsets fit an interval narrower than two launches. At bin M the phasors lie on one short arc. At either adjacent bin the ideal grid phasors cancel. Using the exact interval width gives power above 0.999999995 at M and below 0.000000005 on both sides. Other harmonics can also be bright. The line belongs to the far buyer's recorded response to repeated funding. To interpret it as a free excitation's frequency or as an energy requires an independent clock calibration and a phase that persists when the source is switched off. Run `python3 -IBS spectrum.py`.
