# Y detects an independently produced train of pulses

Put 96 work units at home 15 once. Its neighbours 8, 10 and 12 can spend, and a unit paid back to 15 can start another transfer. Y records **16 arrivals from 12** with all timing motors stopped. When the motors run, Y records the same 16 signals on the same door, with the same payloads. The first 15 come three F pilot marks apart, starting at mark 3. The last arrives at mark 49. O receives a paid report of each one. Moving the deposit distinguishes two trains with the same number of clicks, even allowing unequal and unknown transit times to O. [Registered tests](PLAN.md) · [Captured books](books.json.gz)

This opens a third channel on the [two-way clock experiment](../README.md). The original science release and O's 14th and 22nd requests finish before the deposit. Withdrawing it reproduces every original notebook byte through the final clearing. The deposit size and the collecting boundary are laboratory preparations. After the deposit every transfer inside the four-home region follows ordinary repair. There are no more admissions there. Any payment leaving the region is collected on its first arrival. The powered instruments withdraw all pilot payments on arrival. A separate reporting trial lets each 12→Y signal pay one Y job and supplies two more units at Y. Y spends once at each door, including O. Collecting those payments at their destinations isolates the four-home response from the price of reporting it. The reader checks every receiving door and payload in the pulse against the unpowered case.

### How long does the train last?

| One deposit at 15 | Pulses at Y | F pilot marks at Y | K pilot marks at O on hearing Y's reports |
|---|---:|---|---|
| 42 units, reserved test | 7 | 3, 6, 9, 12, 15, 18, 22 | Same seven readings |
| 48 units | 8 | 3, 6, 9, 12, 15, 18, 21, 25 | Same eight readings |
| 96 units | 16 | 3 through 45 in threes, then 49 | Same sixteen readings |

These marks are elapsed local counts from each observer's cut at the 22nd reply. All the reports arrive before request 86. Y hears every pulse with source bit 8 present on the occupied arm (payload 15) and absent on the vacant arm (payload 7). O's reports preserve that distinction. The first-to-last spans are equal across the two source holdings in F marks at Y and K marks at O. During the 96-unit train O records 46 K marks or 61 total incoming credits between reports.

Counting every incoming credit at Y gives a different reading. Under 2/3/3 funding it counts 102 between first and last signals on either source. Under 2/2/2 funding it counts **91 on the vacant arm and 92 on the occupied arm**. Over that interval the number of signals from 12 and the F-pilot counts agree. One extra O-pilot payment on the occupied arm accounts for the difference. With either source holding the relative frequency recorded on this clock depends on the meter traffic.

Dating Y’s actual first and last detections requires more than subtracting the dates when O heard the reports. The observer books put each detection between earlier and later credits on O’s clock. On the 2/3/3 ring the continuous first-to-last span at Y lies between **44 and 48 O-local K units**, or **59 and 63 units of O’s full incoming-credit clock**. These bounds apply to both source holdings. They allow the report delays to vary. Both clock origins are free.

### Change the frequency while preserving the click count

In a held comparison, Y sees **four signals** from each of two preparations. A 24-unit deposit at 15 gives F-mark dates **3, 6, 9, 13**. A 72-unit deposit at neighbouring home 8 gives **8, 15, 22, 29**. The landing at Y still comes through 12. O's signed causal brackets distinguish the two remote detection spans. Across both guides, both source holdings, both motor programs and both widths, the first is contained in **7–13** K units and the second in **18–24**. O can distinguish their duration even without equal outward and return delays. [Matched-count timing control](remote.json.gz)

### Why the count is predictable

With six units deposited at 15 and all pilots stopped, 15 sends nine payments and receives three. Each of its three neighbours receives and sends three. Thus all four finish with their opening holdings and next doors. Exactly one payment from 12 reaches Y. Routing depends on those holdings and doors, independently of changes to payloads or notebook lengths. Repeating this six-unit preparation gives one further Y click per repetition. Moving all the deposits to the beginning preserves every payer's *total count* at complete settlement by [the finite least-action result](../../../../../exterior_signal/closed_flash/stock_source/LateSource.lean). With terminal collection, each exterior transfer is an exit in that four-home theorem. Therefore a single deposit of 6n units yields n clicks at Y for every supported finite n. This count theorem supplies no dates. A single 42-unit deposit returned the predicted seven clicks on the held run. [Small undriven standard and held prediction](small.json.gz)

The feedback matters. Collect every return from a neighbour to 15 on arrival. Y now receives **five** signals instead of eight at dose 48, or **ten** instead of sixteen at dose 96. The terminal F readings change from 25 to 15 and from 49 to 30. [Open-feedback control](absorbed.json.gz)

This supplies an undriven finite signal and a frequency-sensitive comparison on the reference law, on the measured parts of two Level 202 collars. Each preparation eventually stops. A proper-frequency standard that transfers between gravitational environments would also need an independent physical identification of the emitting process and its clock. The source bit and the extra payment at Y are directly identified here. Neither establishes a gravitational shift of the pulse train.

Run `python3 -IBS read.py` to check all four archives. In the simulator environment run `python3 -IB acquire.py` with no arguments, then with `--absorb`, `--small` and `--remote` separately to replay the native preparations.
