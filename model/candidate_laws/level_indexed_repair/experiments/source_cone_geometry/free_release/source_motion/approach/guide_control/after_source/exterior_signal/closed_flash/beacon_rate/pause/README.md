# A 97-tick pause at the beacon reaches the receiver as 97 ticks

After its eleventh pulse, emitter E waited for **97 extra receipts from its own pilot** before issuing pulse 12. Receiver V received no instruction about the pause. V still heard pulses 2, 17, 28 and 39 through its port 2. Between pulses 2 and 17 it counted **97 extra receipts from its own pilot**, in both the flashed and stopped source preparations. The two later intervals kept their original counts. [Forecast before acquisition](PLAN.md) · [Signed books](books.json.gz)

| Pause and observed pulse pair, at the 12-mark beacon spacing | E span, original → paused | V span, flashed source | V span, stopped source |
|---|---|---|---|
| 97 extra E marks after pulse 11, observed 2 → 17 | 180 → 277 | 181 → 278 | 180 → 277 |
| 53 extra E marks after pulse 23, observed 17 → 28 | 132 → 185 | 131 → 184 | 131 → 184 |

The second pause moved to a later part of the train. Only the interval containing it gained 53 marks. With the wider 16-mark beacon spacing, the first intervention changed the E span from 240 to 337, and V's from 241 to 338 after a flash or 240 to 337 after the stopped control. The later intervention changed E's 176 to 229 and V's 175 to 228 in both histories. Moving the first release from E mark 3 to mark 7 reproduced these changes.

**What is calibrated here?** On these preparations, the change in V's observed span divided by the change in E's observed span is exactly **1**: 97/97 and 53/53. The source flash still contributes the one additional mark in the original 2→17 comparison. The measured response to changing the emission schedule is identical on both source histories. Each of the 40 probes keeps its entire ordered list of payer, receiver and payload entries, including every pulse that misses V. The pre- and post-train source bids are unchanged. With both motors running and the beacon withheld, all scheduled local appointments pass without a science receipt.

For a continuous comparison an issue or arrival can lie between two successive local marks. Each span has a conservative ±1-period endpoint allowance on a uniform local pilot. A change between two such spans has a conservative ±2-period allowance unless the fractional phases have independently been aligned. To interpret the result as a proper-frequency comparison requires a calibration of each pilot to its observer's proper time and a bound on how much inserting the pause changed propagation delay. Identical routing and payloads establish the signed itinerary. They do not by themselves fix that delay in physical units. This test supplies a held relative response for OW-27.

The [original continuously ticking apparatus](../README.md) provides independent E and V pilots, a first-arrival absorbing screen and the untouched held source comparator. The pause adds a wait at E and funds enough additional pilot turns to retain the same observation window after release 40. Both collars (14 and 18) reproduce. Run `python3 -IBS read.py` to check the two streams and every science ticket. In the simulator environment `python3 -IB acquire.py` reproduces the paused archive.
