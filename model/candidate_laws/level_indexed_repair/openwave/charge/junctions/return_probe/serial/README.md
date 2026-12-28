# Two observers identify one donor on one uninterrupted bank

Observers 0 and 1 can determine which of 38 stations received a single unit, including distinguishing a blank, while retaining all their records on one bank. Observer 0 admits 162 individual probe units. Observer 1 then admits 25. Each unit clears before the next admission. The first 24 directional responses from each observer, together with their passive launch records, distinguish all 39 alternatives on each of the 160 enrolled Level 0 seed/priority openings. The last-separating pair in the original block differs at observer 1's 24th probe. [Plan](PLAN.md) · [Exhaustive finite forecasts](forecasts.json)

## 2a · Reading an admission boundary locally

Observer 0 recognizes its own probe admissions and groups its book by their local entry numbers. Its first probe marks the end of the launch. Its 25th admission closes its 24th scored response. Observer 1 has an extra problem. Its book already contains both the launch and transfers caused by 0's entire block before it makes its own first probe admission.

The earlier 162-unit calibration at 0 gives **147 receipts and 147 issues at 1**. For any tested origin, a complete three-door turn at every station gives the same per-door traffic during 0's block. Local work balance fixes that traffic uniquely on this grounded network, as in the [full-cycle proof](../held/full_cycle/README.md). The single-unit walk from the measured opening books confirms all station doors return to their post-launch positions and 1 records exactly 294 entries throughout the block in every one of the 6,240 source-or-blank forecasts. Observer 1 therefore counts **294 entries back from its first own scheduled probe admission** to find its launch boundary. Its 25th admission closes its 24th response. The classifier takes each observer's unbroken book, its own scheduled admission marks, the cold calibration and this fixed count. An extra local launch admission at the observing station is ignored as a source label.

The moving unit follows the current paying door and then advances it. After each unit clears, every working station has its original holding. When the 162nd probe at 0 clears, both holdings and ready doors match those after the unknown launch. Consequently observer 1's probe **directions** are identical to those it would have read on a separately prepared copy probed first at 1. Its local credit has meanwhile advanced by 147. All preceding transfers and their full ticket words remain in both notebooks.

## 2b · Comparing the two local histories

| Enrolled openings, both priorities | Single donors identified | Blanks identified | Last separation using equal prefixes at both stations | Last probe needed at 1 given all 24 scored at 0 |
| --- | ---: | ---: | ---: | ---: |
| Seeds 5000–5063 | 4,864 / 4,864 | 128 / 128 | 24 | 24 |
| Seeds 6000–6015 | 1,216 / 1,216 | 32 / 32 | 18 | 6 |

These are local admission numbers. In the actual serial protocol all 162 probes at 0 finish before 1 makes its first. Knowing all of 0's 24 scored responses can shorten how long 1 must continue. On the second block, the equal-prefix test has its last split at seed 6008, between 21 and 22. Given 0's complete scored record, the longest wait at 1 is six probes, at seed 6005 between 7 and 13.

On seed 5007, origin 28 and origin 31 agree through 0's entire scored book and 1's first 23 probes. On its 24th probe observer 1's clock advances from **285 to 288** in both cases. Its three arrivals come through doors **2, 1, 0** for origin 28 and **0, 1, 2** for origin 31. On seed 6000, donors 29 and 30 gave the same pooled reading under the [alternating probe](../alternating/). In the serial experiment, observer 0 distinguishes them on its 18th probe even though both readings span credits 126 to 129. For the last serial split on seed 6005, observer 1 starts at credit 258 and receives **one** payment from the challenge after origin 7 or **three** after origin 13.

Native runs cover every donor and blank on seeds 6000 and 6008 at both priorities, the last-separating pairs and a blank on seed 5007, and the six-probe pair on 6005. The decoder compares each native pair of books against the full 39-hypothesis menu before inspecting the launch label. The independent audit then checks local holdings and doors during 0's block and matches every working transfer to the sequence of ticket masks at the receiver. The [uncut continuation books](books.json.gz) append to the linked [original](../held/calibration.json.gz) or [additional](../alternating/calibration.json.gz) cold opening. [Measured credit windows and witness words](readings.json)

This establishes localization of an enrolled, externally funded preparation through a particular set of observer interventions. The complete finite identification also determines that origin's calibrated parcel reading. It supplies no energy scale or evidence that the odd parcel is electrically charged.

The observers also exchanged their candidate readings, returned the identification and acknowledged agreement or rejection through counted payments. [Seven two-way reporting trials](report/README.md)

Run `python3 -IBS forecast.py` to repeat the full comparison, `python3 -IBS check.py` for the native reader and `python3 -IB acquire_serial.py` to reproduce the serial banks.
