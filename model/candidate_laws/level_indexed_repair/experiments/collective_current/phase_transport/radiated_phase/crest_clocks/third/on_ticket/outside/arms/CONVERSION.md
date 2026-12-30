# Can a change of clock reconcile the two laboratories?

**Yes at the earlier half-period tolerance, with an explicit choice of conversion.** Under this choice every value from 0.601876 through 0.609200 guide periods per work length passes all 19 comparisons. The same values leave time for all 114,396 priced payments in the twelve train records. The exact optical slope is too high for this construction.

This is a retrospective compatibility calculation on level-indexed repair v0.1. The final law remains open. Run `python -IBS conversion.py` to [check the construction](conversion.py).

In a [later joint preparation](link/README.md), the guide pilot counts two payments between reports carrying the four matching passage types. Two local books distinguish that count from three and four. The conversion of those counts to a duration still needs a stable pilot and equal reporting delays.

## 2a · Which periods?

On the [returning guides](../../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/README.md), 1950 counts one pilot period G per two prompt transfers. On the [train](FLIGHT.md), P and R each count four signed passages for one opening interval T. Test the hypothesis that one prompt transfer on the guide costs one train passage in time. That gives **T = 2G**. The hypothesis supplies a common unit. The records do not force that unit across laboratories.

Keep the guide's comparison rule of half a guide period on each total. Compare a common price g times the measured work length with eight route durations, eight opposite releases, two local purchases and one optical difference. The reader bounds the square roots on both sides. All 19 comparisons hold throughout the stated interval by checking its two ends. This is a sufficient interval. Its endpoints were chosen after inspecting the data.

## 2b · A simultaneous assignment for the train

Use the twelve radius 52 [unmarked continuations](../README.md). Join the two short full trains to their [larger panels](flights.json.gz). Take every measured length on the original 17 stations from their separate purchase trials. Require at least g times that length between each matched issue and receipt. There are 34 priced directed contacts per trial. No labels or additional purchases enter the dates.

1. In each book group consecutive receipts with the first three ensuing issues, or all if fewer. Collect further issues and opening issues in groups of up to three.
2. Require the receiving group to be one unit later than the issuing group for every matched payment. Require successive groups at a station to increase by at least one unit. Eliminate the equalities by tracing paths. The remaining inequalities are lower bounds on component offsets. The reader constructs offsets by relaxation and checks every equality and inequality.
3. Give one unit the duration G/2. All eight-to-ten intervals at R span eight units, and the opening spans four. Other successive R receipts have different separations in every trial. This is where the construction departs from the [uniform pilot comparison](../PAIR.md). The earlier exclusions under fixed pilot dates stand.

The largest squared work length on those contacts is 194/288. Thus g up to $6/\sqrt{97}$ fits the coarse assignment. The [exact optical slope](../../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/README.md) exceeds that ceiling. Allowing half a period on the optical difference matters.

**Strict order control.** The coarse assignment leaves entries in one group tied. In millionths of G add 0, 1, 2 by receipt position and 3, 4, 5 by issue position. This preserves the order of every book and shortens any priced interval by at most five millionths. At g = 0.609200 even that loss fits. The two measured R spans retain their lengths because their endpoint slots match. The fine dates witness the order and lower bounds only. They need no repeatability at that finer resolution.

A uniform price for every leg, a zero handling time and the proposed change of unit are separate questions. The train test imposes lower bounds on individual payments. The guide comparison tests totals. A fit at the chosen resolution cannot calibrate proper time or remove the discrepancy with the exact optical reading.

## A test with the optical reading fixed

Take the measured optical difference as exact. This sets g between 0.613979193518 and 0.613979193523. All 18 other totals miss by less than 0.034 guide periods at this price. What can F say about T/G without adopting the group dates above?

**Four payments alone exclude T/G = 2 if each ordinary payment costs at least its price.** Between F's first and second issues to R, the two stations and 62832 record these contacts in order. Entry numbers begin at one.

| Issue | Receipt | Squared work length |
| --- | --- | ---: |
| F at 4 | R at 2 | 193/288 |
| R at 4 | F at 5 | 193/288 |
| F at 6 | 62832 at 6 | 192/288 |
| 62832 at 7 | F at 7 | 192/288 |

F issues again to R at entry 10. Even allowing zero handling time, on all twelve trains

$$T/G \geq 2g\big(\sqrt{193/288}+\sqrt{192/288}\big) > 2.00785.$$

This test uses no timing repeatability. It needs the lower bound on **ordinary** payments. Pricing only first deliveries does not justify this step. With the [two directed responses held fixed](FLIGHT.md), the five first deliveries instead require T/G above 2.01046.

**A feasible comparison at T/G = 2.016.** Stretch only the train dates above by 1.008. The optical price is below 1.008 times 0.609200. All the previous strict lower bounds therefore hold at that price. Within the coarse assignment giving every payment one common interval, the longest purchased contact puts the threshold between 2.01566 and 2.01567. More general assignments can give other thresholds.

This brackets the **minimum feasible ratio** for the ordinary-payment test between 2.00785 and 2.016. It gives no upper limit on the physical ratio. The 0.8% stretch was chosen using the comparison data. An independent experiment would need to distinguish the two rates on the same pair of clocks.
