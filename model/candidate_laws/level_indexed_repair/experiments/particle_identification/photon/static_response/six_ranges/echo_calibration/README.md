# What can Ada and Bea measure with two clocks and a return signal?

Ada can predict how many ticks a delayed reply adds to her wait. With two direct clocks she counts one extra tick for each extra tick Bea waits. With a divided clock at Bea she counts three. Predicting the **date** of the reply also requires a comparison of their clock phases. On the tested immediate circuits, Ada can independently measure the length of the guided trip by counting from her launch issue to her closing issue. [Original forecast](PLAN.md) · [Intermediate launch forecast](PHASE_PLAN.md) · [Circuit forecast](ROUTE_PLAN.md)

### Two clocks on one flight (2a and 2b)

Six stations share a ring. A caller and a reflector each receive ticks as real payments from a neighbouring station outside the ring. Each clock starts with 32 prepaid motor turns. A direct motor pays the observer once per turn. At a divided clock a second station pays the observer on every third motor arrival. The apparatus withdraws the clock deposits after receipt. Disconnecting this withdrawal lets an unilluminated caller issue a false science payment. Mounting the clocks funds and sets doors on those exterior branches. The reader checks each science transfer, in both books, against the original flight through Ada’s closing issue. The controls with a dark launcher or a stopped signal gave no return by caller tick 24. [Hardware and controls](meters.py) · [Original unclocked surveys](../../README.md)

The caller launches on a tick of her own clock. In an immediate trial the reflector already holds one grant and can reply upon receipt. In a waited trial the signal stops at an initially vacant reflector. After the designated wait on its clock, the apparatus funds one reply. The matched zero-wait control measures the effect of replacing the resident this way. Each date counts clock receipts **preceding the event in that observer’s book**. A return receipt and its subsequent acknowledgment can have different dates. The default run preserves the original payer priority. Two further runs put a clock receipt first or last among receipts in the same visit. The small experiment runs on the complete Level 1 sphere. Two independently initialized collars give identical records on the bounded Level 202 patch. [Acquisition](acquire.py) · [Independent reader](read.py)

On Level 202, let Ada at station 0 call Bea at 2 with the original exterior neighbours initially vacant. The science circuit runs 0→5→4→3→2→1→0. Ada launches at tick 1 and Bea waits four of her ticks. The observers record:

| Bea’s clock | Ada issues | Bea receives | Bea replies | Ada receives the return | Ada issues acknowledgment |
|---|---:|---:|---:|---:|---:|
| Direct | 1 | 3 | 7 | 7 | 8 |
| Divided | 1 | 0 | 4 | 13 | 14 |

Each observer dates the events in its own journal. Comparing their elapsed times requires an actual clock calibration.

### Which clock forecasts survive a new launch?

For each level, the two gears, three receipt orders, three exterior mountings and six directed endpoint pairs give 108 comparisons. Calibrate each configuration at caller launch 1 with remote waits of one and two. Withhold the four-tick wait and delay the launch to tick 4. **All 864 held trials** across the two levels reproduced both predicted caller intervals. Launches 1 and 4 share a phase of the divided clock. [Level 1 books](books1.json.gz) · [Level 202 books](books202.json.gz)

At caller launches 2 and 3 the same calibration predicted **648/648** direct-clock returns and **0/648** divided-clock returns. The misses range from two ticks early to two ticks late. Taking just the one-tick wait at each new phase resets the offset. The previously measured rates then predict **864/864** held two- and four-tick waits across both gears. For example, at launch 2 on the Level 202 circuit above, Ada expected a 12-tick interval using the old offset. She counted 14. A one-tick wait at that phase costs her five ticks, giving the held prediction $5+3(4-1)=14$. [Level 1 phase tests](phase1.json.gz) · [Level 202 phase tests](phase202.json.gz)

**A comparison that transfers to another launch.** Bea's first receipt tells which phase her clock had reached. Fit the rate from the original one- and two-tick waits. Starting from the training return date, add this rate times the change in Bea's predicted reply date. Bea can calculate that date from her new receipt and the requested wait. The reply itself and Ada’s return stay hidden. On three specified routes with the same startup, at launches 5 and 6 and new waits of three and five, the two-date calculation predicted **48/48 caller return dates**. Discarding Bea’s receipt date predicted 24/24 direct-clock returns and 0/24 divided-clock returns. The observers can compare that forecast when they exchange notebooks. [Prediction recorded before acquisition](CLOCK_BRIDGE_PLAN.md) · [Held books](clock_bridge.json.gz) · [Reader and native replay](clock_bridge.py)

### What does the ruler measure?

Calibrate Ada’s **launch issue to closing issue** on the first set of immediate trips. One caller tick covers two bilateral science payments on these guides. Freeze that rule, choose the first responder as the reflector, and acquire every distinct ring-only first-return circuit in the six-source archive on each mounting. At each level, six mount/caller/reflector/circuit combinations recur from the original enrollment. All **90 new combinations** also give the predicted closing count. Of those, four have eight payments and three have ten. The earlier return receipt is separately visible. [Independent circuit reader](circuits.py) · [Complete Level 1](circuits1.json.gz) · [Bounded Level 202](circuits202.json.gz)

### Equal work bills, unequal return times

For seven selected configurations per level we repeated the work purchase on the **same mounted starting preparation** as the echo, including all ready doors and clock residents. Give 96 grants to either endpoint on separate copies and let ordinary repair clear. The motors receive no drive during these purchases. A blank copy records no payments. Let $C(i|j)$ count issues at $i$ when $j$ buys. The squared work range is $[C(A|A)+C(B|B)-C(A|B)-C(B|A)]/288$. [Matched purchases and decoder](matched_work.py) · [Observer books](matched_work.json.gz)

| Level 202 circuit from Ada at 0 through Bea at 5 | Four endpoint issue counts | Squared work range | Ada’s elapsed ticks to receipt | To closing issue |
|---|---|---|---:|---:|
| 0→5→4→5→0 | 209, 215, 120, 118 | 186/288 | 1 | 2 |
| 0→5→4→3→4→5→0 | 209, 215, 120, 118 | 186/288 | 2 | 3 |

On Level 1 the same two routes each give 200, 200, 104 and 105 issues and a squared work range of 191/288. The same difference in return times survives. Even the **four individual endpoint counts** leave the guided duration ambiguous. Ada can distinguish these two preparations in her ordered work book. When she buys the 96 grants, its first twenty entries agree. Entry 21 is a receipt on the four-contact preparation and an issue on the six-contact one. This retrospective comparison holds on both levels. A reciprocal radar distance needs a rule selecting the path and accounting for the reply.

The converse also survives the matched purchase. On the Level 202 holding mount, station 0's squared work ranges to 1, 2 and 3 are 191/288, 284/288 and 312/288. Their native immediate return times are 0, 2 and 2 elapsed caller ticks. A tick count of zero means launch and return lie in one local clock bin. The two more distant stations share one six-payment circuit and the same timed return despite their different work prices.

The separate [canonical work survey](../work/README.md) covers all three exterior mountings. At any one receipt priority, allowing one tick of unresolved timing per interval leaves a common proportionality between return time and square-root work range possible on the original three-reflector comparisons. The return-receipt intervals across all three priorities and stations share no common scale. Using the closing issue admits a common scale. The canonical work purchases start with different doors from the nearest-reflector echoes and omit the added meters. These comparisons constrain that specified use of the canonical ruler. [Scale interval calculation](read.py)

For **OW-03** the clocks calibrate elapsed time on the prepared guide. Timing an undriven phase of the identified matter excitation and comparing it with its independently measured energy is still required. For **OW-20** the two purchasing procedures distinguish guided travel from work distance. A signed force or potential at independently established far-field ranges remains to be measured. For **OW-30** the calibrated detector times still need corresponding spatial phase differences for the same released matter wave. The gravity team’s [three-clock radar comparison](../../../../../source_cone_geometry/free_release/clock_ruler/README.md) uses a different source and retains a range of reciprocal transit times. Transferring a unit between the two experiments requires an overlapping observer measurement.

Run `python3 -IBS read.py` for the two-clock and work comparisons, or add `--dates` for each local event. Run `python3 -IBS circuits.py` for the held route survey. In the native environment run `python3 -IB meters.py` for the hardware controls, then `python3 -IB acquire.py`, `python3 -IB acquire.py --intermediate` and `python3 -IB acquire.py --circuits` to regenerate and compare the source books.
