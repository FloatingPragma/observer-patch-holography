# Which clock reading distinguishes a delay?

On the [timed Level 202 return](../README.md), let observer 417 wait zero, one or two extra payments from 422 before passing the unit to 160. Let the clocks at 1950 and 1947 separately miss zero to three pilot marks during that trip. Both receivers can keep **identical complete journals for two different waits**. They recover the duration on all 384 returning trials when they compare the payment records with either pilot issuer. [Initial test](PLAN.md) · [Closing protocol](CLOSING.md)

The [relay comparison](leg_time/README.md) identifies the locations of extra waits from local payment books and checks how far the timing rule transfers to a second laboratory.

### Compare the same events

1950 releases the unit on its second receipt from 1945. If the unit returns from 1949, it funds one part of a three-payment report. Two more units were held for this purpose. The third payment reaches 1947, which already received the launch and now acknowledges the report. The apparatus collects the two spill payments. On 16 trials with an empty selected store the flight stops there and the two reserved units produce no report.

Measure A from the issue at 1950 to the return from 1949, counting intervening payments from 1945. Measure B between the two receipts at 1947 from 1950, counting payments from 1930. Each full local credit interval is its pilot count **plus one**, including the terminal science or report receipt. The installed three-sector hand advances on all those credits. Identical books imply identical pointer readings.

**A correction to the proposed timing rule.** The [plan](CLOSING.md) forecast one extra reporting period at 1947. The report is the next eligible issue at 1950, on the same outgoing door as the launch. Both endpoints of B include the transfer to 1947. In the prompt protocol the two offsets cancel, so the uninterrupted prediction is B = A. Subtracting one period from B would miss every uninterrupted comparison. The reader tests the corrected relation on the recorded trials.

Let T be the no-pause pilot duration for this route plus the independently recorded extra wait at 417. A and B read T minus their respective missed marks. The larger of A and B recovers T on all **168** trials with at least one uninterrupted counter. On the remaining 216 it is short by the smaller loss. In 16 paired controls adding one period of wait and one missed mark at each endpoint preserved both complete endpoint books. The additional wait appears at 417.

### A second reading of the same interval

For each endpoint find the last pilot receipt preceding it. Match that receipt to its issue by payer, door and ordinal. At the issuer count **its own incoming credits between those two issues**. In the 1950 comparison the issuer is 1945, paid by 1932. In the 1947 comparison it is 1930, paid by 2021. Both issuers continue receiving while their own issues are gated. The closing report's spill at 1945 comes after its second matched issue. This retrospective reading recovers T independently on each issuer’s book on **384 of 384** trials. The decoder uses neither the pause settings nor 417's record. The check uses the separate no-pause flight and the measured wait at 417.

The match requires the endpoint receipts to fall in the same pilot groups as in the reference comparison. Here the pauses end before the final group. The continuing pilot sources, prompt service and receipt priorities are supplied. The result establishes a common operational time for this apparatus. Identifying that time with proper duration of a freely evolving modular clock still requires a physical standard.

**Information in the records.** Give equal weight to the 48 combinations of wait and missed marks on any fixed returning preparation. Group trials by exact equality of every available payment word. In each class the best possible guess of the relay wait is the most frequent recorded wait. The last column is the conditional Shannon entropy in bits.

| Observers sharing their books | Best correct guesses out of 48 | Remaining uncertainty |
|---|---:|---:|
| 1950 | 24 | 1.125815 |
| 1950 and 1947 | 30 | 0.812907 |
| Both and either 1945 or 1930 | 48 | 0 |

This is uncertainty about a delivered delay under a specified preparation distribution. The entropy of a physical region at fixed proper volume is a separate measurement.

**A message during flight.** After passing the launch, 1947 can use its eighth subsequent receipt from 1930 to report to 1950. Calibrate the normal arrival on one prompt reference. Adding the shortfall in the report date recovers all 72 early-loss comparisons including the reference. A loss after the message defeats this correction in eight controls. Moving the message to receipt sixteen restores the comparison. [Timed messages](witness.json.gz)

### Independent prediction on two more route lengths

The [other optical experiment](../../joint_calibration/README.md) suggested recording whether 1930 first hears from 1935 before paying 1947. Write f = 1 if so and 0 otherwise. At fixed store selection and guide, three collected preparatory discharges at 164 or 1947 cross that starting phase. Let k be the launch mark at 1950. Use the separate optical duration T₀ measured at 160 on a matching vacant guide. With uninterrupted pilots, 1947 sees the launch at k + 1 − f and 417 sees the unit at k + T₀ − 15 − f. The phase cancels from their difference. Dates count the pilot receipts **before** the selected event.

| Optical T₀ | 417 date less 1947 date | Return via filled 1603 | Return via filled 189 |
|---:|---:|---:|---:|
| 23 | 7 | 19 | 20 |
| 24 | 8 | 20 | 21 |
| 26 | 10 | 22 | 23 |
| 27 | 11 | 23 | 24 |

Both dates agree on all 192 trials. The two measured prices select the 96 first returns and the 96 stops. The routes with T₀ = 24 and 26 extend the previous two lengths. These dates transfer a clock convention between optical and single-unit preparations. The store lies directly on the route. Establishing an exterior gravitational delay requires a source contrast with the relay and pilot effects independently controlled. [Prediction](PHASE.md) · [Crossed exposures](phase.json.gz) · [Closing reports](closing.json.gz)

Use `python3 -IBS read.py` to verify all signed comparisons. In the simulation environment run `python -IB acquire.py`, `python -IB acquire.py --closing` and `python -IB phase.py`. Each acquisition compares both collar widths.
