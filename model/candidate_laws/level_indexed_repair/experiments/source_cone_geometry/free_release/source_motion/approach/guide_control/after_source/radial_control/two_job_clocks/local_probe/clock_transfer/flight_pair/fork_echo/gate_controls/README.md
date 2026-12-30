# Which part of a late echo did the signal spend travelling?

On a fixed Level 202 ring, O opens its shutter after a numbered payment from K, sends a marked request to Y and listens for Y’s marked answer. Moving the opening changes even the **sign** of the source effect. On K21 the return with a retained unit arrives sooner. On K39 it arrives later. Each number in the table names the open interval after that pilot mark. F payments mark Y’s own clock.

| Source at C | Shutter after K | O sends after K | Y receives after F | Y replies to O after F | O hears after K |
|---|---:|---:|---:|---:|---:|
| Vacant | 21 | 22 | 23 | 33 | 32 |
| One unit | 21 | 21 | 21 | 21 | 21 |
| Vacant | 39 | 40 | 41 | 43 | 42 |
| One unit | 39 | 39 | 39 | 129 | 129 |

These are the long-first, 222-funding runs on the [priced source and surveyed fork](../README.md). The signed unmarked issues and receipts predicted each new exchange before acquisition. The new K10, K16 and K21 openings reproduced all 96 predictions across both source holdings, both funding programs, the ring and bypass, the two detour placements, the direct route and the withdrawn second science flight. Closing Y’s shutter removed the marked answers at K21. Repeating the K21 acquisition on the wider collar reproduced every optical bit. The instrument adds a label and a shutter. The acquisition verifies that clearing the label recovers every original journal byte. [Plan](PLAN.md) · [Native acquisition](acquire.py) · [Independent reader](read.py)

### A round trip inside one local tick

Every one of the 32 preparations has at least one new marked request, reception, response and return between consecutive K receipts at O. In any timing account respecting those records, travel out plus Y’s wait plus travel back in that exchange takes less than that local interval. If each holding has stationary outward and return times on this link, their sum is below one K period **separately on each holding**. This conclusion uses no calibration of Y’s clock. The outward and return times can differ.

There are 4,042 matched direct tickets in the 32 underlying histories. All of them simultaneously admit a stationary reciprocal leg of one-quarter K period. In fact each holding independently admits *every* leg duration strictly between zero and half a period, even under the same affine calibration for all three local pilots across holdings. The [full-history check](dating.py) assigns dates to every issue and receipt in each trial. At zero and half a period the limits obey weak order. At a quarter-period every causal edge is strict. Interpolation gives every interior value while preserving every signed comparison, including both gates. This establishes two opposite possible signs and zero for the source change in travel time.

### Allow every signal a different travel time

On the late run Y receives the request in F39 and sends to O in F129 when C is occupied. It counts 90 intervening F marks. With C vacant Y receives in F41 and sends in F43, counting two. Y can report those counts directly.

Treat a K interval as one unit on O’s clock. The late occupied echo takes between 89 and 91 such periods. On the vacant run it takes between 1 and 3. The extra elapsed time exceeds 86 periods. How much could have been spent in transit if the speed varied on every ticket?

Let W be the occupied time between Y receiving the query and issuing its answer to O, expressed on O’s scale. The signed histories establish three comparisons. Y received before its F40 and answered after its F129. Y’s F11 precedes O’s K12 by paid causal comparisons. O’s K129 precedes Y’s reply. If Y’s pilot has an unknown constant period f in O’s units on this *one* run, those comparisons imply

    W > 89 f          W > 117 − 29 f.

The two bounds intersect at f = 117/118. Thus W exceeds **10413/118 ≈ 88.25 K periods**. Since the entire vacant echo takes less than three periods, **more than 10059/118 ≈ 85.25 extra K periods belong to Y’s wait**. No propagation speed, reciprocity, clock synchronization, common Y clock rate or stationarity of either leg enters this inference. Using the K and F clocks alone, with independent unknown F periods and phases on the two preparations, the sharp open interval for occupied minus vacant travel time is **(−145/72, 325/118)**, about −2.01 to +2.75 K periods. The reader verifies signed order at the limiting dates and a strict interior assignment on the complete books. [Finite implication](Wait.lean)

Even if the occupied signal takes longer to travel, its extra travel can explain less than **3.21%** of O’s measured late excess: the extra travel is below 325/118 periods and the excess is above 86. Y’s extra waiting therefore accounts for more than **96.79%**. A shorter occupied travel time also fits the records, in which case Y’s extra waiting exceeds the whole observed excess.

Y’s pilot can also drift. Let R bound the ratio of its mean period from F11 to F40 to its mean period from F40 to F129 on the occupied run. The same comparison gives W > 10413/(89 + 29R). Even an early mean twice the later one leaves more than **67.8** excess K periods at Y. Equal duration of K intervals is a local clock calibration where numerical differences are expressed in periods. The ordering in the table and the return between two consecutive receipts hold directly.

These measurements identify a source-sensitive response schedule and bound the part of the late echo that could be travel. A gravitational delay still requires evidence choosing it among the allowed travel times and independently identifying signal propagation in the observers’ measured geometry.

At the same two openings Y also changes the direction of its first answer by about 75° on a four-station work survey, even with the incoming port, complete request byte and source holding fixed. Changing O's funding schedule can remove the source-dependent turn at K21. [Paid bearings on the issuing visit](BEARINGS.md)

**Replay.** Run `python3 -IBS read.py` here. In the simulator environment run `python3 -IB acquire.py 10`, repeat with 16 and 21, and run 21 with `--mute` and with `--held`. From the RER Lean project use `lake env lean /absolute/path/to/Wait.lean`.

O and Y also compared 128 of Y’s periods without assigning a constant rate to Y. Across 32 transfers between source preparations, a clock calibrated on the first 76 marks forecast an interval containing the held 149th mark’s signed bracket. [Rate calibration and its resolution](RATES.md)

A [funded prompt reply](matched/README.md) isolates the reflector’s response price. A [five-station survey and a held sixth buyer](virtual_frame/README.md) compare the work ruler with two spatial realizations of the same 28 contacts.
