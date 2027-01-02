# A one-credit change at 3 reaches both stations

**2a and 2b · bounded Level 202 opening 1486.** The [first prediction](RESERVE.md) failed for 40 at receipt 124. Delaying ten credits instead of nine brings its first difference forward to **123**. On two fresh pairs the [registered predictions](PHASE_PLAN.md) for **both** endpoints and both priorities all held. The size of the delay in credits depends on the preparation.

Read the first lap after clearance at 19 and 40. Give X of 1040 to 3 and the rest to 10. Withhold the stated number from 3 until its own payment to 8, following the [original protocol](RESERVE_PLAN.md). Compare the low and high X at the same hold and priority. Each entry is the first receipt at which the two **local peer marks** differ. The controls include zero holds.

| X pair | Payment | Hold | At 19 | At 40 |
|---|---:|---:|---:|---:|
| 104 and 936 | 80 | 0 / 9 / 10 | 34 / 31 / 31 | 33 / 33 / 31 |
| 208 and 832 | 150 | 0 / 13 / 14 | 64 / 61 / 61 | 65 / 63 / 61 |
| 416 and 624 | 290 | 0 / 9 / 10 | 127 / 124 / 124 | 126 / 126 / 123 |

* At receipt 31 with ten held, the two raw pairs were (153,147) and (150,150). At 61 with fourteen held, each mark was exactly 30 higher. At receipt 62 the marks at 40 already agreed again. An observer who keeps only the latest value would miss the distinction.
* The ten-credit correction at 416 gave (246,240) versus (243,243) at receipt 124. The zero and nine controls here come from the first experiment. This correction was registered **after** the original miss.
* In every case the initial withholding precedes the comparison and restoration follows both target receipts in signed order. The endpoint signed books and all eight totals are unchanged at fixed X. Each high-X arm reproduces its entire undelayed run. The law can change the order observers record while keeping those totals fixed. That distinction alone supplies neither physical durations nor a source of gravity.

[Native records](phase.json.gz) · [Replay](phase.py) · [Acquisition](acquire_fronts.py). Run `python3 -IBS phase.py` and `python3 -IBS reserve.py` here. Run `python -B acquire_fronts.py --phase` in the project environment to reproduce all 28 trials including both priorities. Each traversal gave identical records and the repeated collection agreed byte for byte after decompression.
