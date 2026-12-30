# Timing 2,048 consecutive openings from two reports

Observer 62737 repeatedly pays 62742 through the same door. Observer 1945 counts its own payments to 1950 between two reports identifying the second and the 2,050th such issue. **It counts 4,096 pilot marks across the 2,048 source intervals.** A controlled hold at the final relay changes its count to 4,097.

## What the observers compare

Let F be 62737, R be 62742, B be 62832 and P be 63112. Let T be the elapsed time from one F issue to R to the next, if these intervals have equal duration. Let G be the duration of a mark supplied by 1945 to 1950, if those periods are uniform. All readings come from signed entries in local books.

At the start of interval k, F pays P and R together after hearing from B and P. R returns the payment to F, F pays B, and B pays F back before F again pays P and R. These four connections between identified payments have the same local passage types at every recurrence. In each case the reader checks the full incoming list of doors, the following list of outgoing doors and the selected slots. P hears from F and pays 63201 to issue report k. Both original radius-52 short train windows have the same four local types on the opening and the same signature for P's report. The new apparatus uses five funded neighbours and their helpers to sustain the sequence. Their funding conditions use local receipts.

From P the report travels via 63201 and 363 further stations. Each designated receipt, with two supplied units, funds a complete turn. The receiving laboratories collect spills on delivery, including the report at 1945. Every entry remains in the books. The guide runs alongside the source, with separate funding. Supplying the pilot at 1945 lets 1950 count its launch and return on its own receipts.

| Source intervals | Reports admitted after the splitter | Prompt reading | Controlled reading |
|---:|---|---:|---:|
| 128 | First and 129th | 256 | 257 |
| 256 | First and 257th | 512 | 513 |
| 2,048 | First two and last two | 4,096 from report 2 to report 2,050 | 4,097 |

On the 128- and 256-interval controls a hold of one service cycle is imposed after the second admitted report reaches an intermediate station. In two further trials every report propagates. All adjacent arrivals are two pilot marks apart. Through each of the 364 relays the full local type repeats from report 2 through the last one. Report 1 starts the line with a different intake at every relay.

On the long trial the four selected reports arrive at marks 183, 185, 4,279 and 4,281. The first report in each pair prepares the relay intake for the second. In the prompt condition each of the 364 stations has identical receipt and issue types for the second report of either pair. On the control, 1932 holds the fourth report until its **next receipt from 1945**. The first three dates agree, the fourth becomes 4,282 and only the final relay changes its selected local type between the second reports. Reading a phase or a source duration from the delay control would require correcting that measured change first.

The guide returns on 23 marks on the standard opening. Changing the sector and the chosen store gives 19, 20, 23 and 24 marks. The sparse 256-interval report reading stays at 512 on all four guides. The acquisitions reproduce every signed word on collars two and three with both service enumerations. [Source and instrument](apparatus.py) · [Acquisition](repeat.py) · [Receiver books](reports.json.gz) · [Long records](long.json.gz)

## What the count implies about duration

Here the **elapsed interval averaged over all 2,048 repetitions** already suffices. Suppose the selected reports at the two ends have equal elapsed delay relative to F's corresponding issues to R, including the offset to P's issue and all transit and handling. Suppose 1945's selected issues are uniform in the duration being measured. A report dated k lies strictly between issues k and k + 1. If two report dates differ by D, their elapsed interval in these units lies strictly between D − 1 and D + 1. With D = 4,096 the result is

    4095/2048 < mean source interval / G < 4097/2048.

The upper endpoint is 2.00048828125. For a proposed stationary lower time price on each of the four paid legs, sum all 8,192 required durations between the selected source endpoints. That test uses the mean directly and allows the durations of successive openings to vary. Identifying the mean with one specific opening T requires a further repeatability condition. Equal time for each matching complete passage type, with a consistent definition of both ends of a transfer, suffices. Transporting T or G to an earlier preparation also requires that calibration to transfer. The matching types and the four calibrated guide readings provide concrete comparisons for those assumptions. The books resolve an integer count. Physical clock uniformity and equality of subperiod reporting delays remain open.

Run the checks with `python3 -IBS clock_read.py`. In the simulation environment replay `python -IB repeat.py` and `python -IB repeat.py --long`. [Timing reader](clock_read.py)
