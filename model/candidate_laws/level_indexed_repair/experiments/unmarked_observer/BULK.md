# One grant, one reader and two forecasts

On two complete level-0 spheres, observer 0 can predict which of six outlets will collect four subsequently released units. A single diagnostic grant of 178 units starts the reading. Its first 155 local entries, reduced to one bit each for paying or receiving, distinguish all 1,944 enrolled preparations. The two forecasts agree with all 3,888 four-unit trials. [Reader and predictor](bulk_read.py) · [Results](bulk-readings.json)

## How 0 makes the forecast

Each sphere supplies 972 separately cleared preparations. They are indexed for calibration by the initial grant counts at stations 0 and 1. Earlier one-unit trials record which outlet received a unit from each source and, for sources 0 and 1, how a release changes the working stations’ next paying sides. Call the calibrated change for source 0 one step. On the two spheres these steps form twelve cycles of length 162. A grant of 178 is the smallest grant larger than 16 which returns every preparation to the same final sides as 16. The counting theorem gives that equivalence, and fresh chronological settlement checks it separately on every preparation. [Single-release calibration](../three_source/README.md) · [Counting law](../../RULE.md) · [Native acquisition](bulk_acquire.py)

The reader learns a dictionary from the diagnostic prefixes to the **initial** paying sides. Only the initial profile labels select the distinguishing length. Given a prefix and the intended four-unit release, it looks up the initial profile, applies sixteen calibrated steps to reach the closing profile and adds the four single-source outlet responses in succession. The two settings fund (2,1,1) or (1,2,1) units at stations (0,1,8). Native tests make those grants in one batch on separate copies of the cleared bank. Stations 32–37 count payments on their respective collector contacts. The six predicted counts agree with these six readings in every trial. No later four-unit count enters the dictionary.

Observer 0 knows where its diagnostic book begins. It receives no intermediate funding or clearance messages. Every 178-unit diagnostic produces 734–754 local entries. Reading just the first 155 therefore requires no end signal, clock scale, door labels or packet contents. Keeping the local door as well as the direction reduces the shortest fixed prefix to 135 entries. Removing the last entry from either reader leaves a pair with different four-unit counts. These minima were found on the complete enrolled menu. Transfer to another preparation family remains open.

## Where the decisive bit occurs

On sphere 1901, compare two openings indexed by the funding at (0,1). Both give 0 the same first 154 bits, including 55 receipts. Entry 155 is an actual payment on the same contact to station 11, physical address (5,1), in opposite directions. Both carry packet mask 31. [Reacquire the two entries](bulk_witness.py) · [Signed entries and subsequent counts](bulk-witness.json)

| Opening | Observer 0's entry 155 after the grant | Receipt clock before → after | Later outlets 32–37 for (2,1,1) | Later outlets for (1,2,1) |
| --- | --- | --- | --- | --- |
| (100,0) | Receives on side 1, notebook entry 774 | 313 → 314 | (1,1,0,0,1,1) | (1,0,1,0,1,1) |
| (118,4) | Pays on side 1, notebook entry 858 | 346 → 346 | (1,1,0,1,1,0) | (1,1,0,1,1,0) |

## A shorter pulse on the same preparations

With a single grant of 16, all subsequent outlet counts still agree with the 178-unit trials. The shorter exposure can leave exactly the same compact signed words at all four local stations even when the later counts differ. A signed word here contains the direction, local door and packet labels of a payment. The controls compare these post-grant words alone. They do not compare earlier notebooks or live remote clock reports.

| Stations read at dose 16 | Distinct complete word sequences | Classes with conflicting four-unit forecasts | Conflicting classes after also receiving all six diagnostic outlet totals |
| --- | ---: | ---: | ---: |
| 0 | 1,891 | 44 | 7 |
| 0 and 11 | 1,939 | 4 | 2 |
| 0 and its three neighbours 3, 5 and 11 | 1,943 | 1 | 0 |

On sphere 1879, (115,3) and (115,4) give identical words at all four stations. The later (2,1,1) test gives (0,0,1,1,1,1) versus (1,0,1,0,1,1). The diagnostic outlet totals themselves already differ, (3,3,3,2,2,3) versus (3,3,3,3,2,2). The archive includes the common words, the separate four-unit outcomes, fixed-length controls and prefix-free local stops for each neighbourhood tested. Other station placements give different instruments. [Neighbourhood comparisons](bulk-readings.json)

Both doses measure a prepared medium. The actuator supplies the initial grant, the known start of the read window and the subsequent four-unit setting. It admits the four-unit test after clearance. The inference establishes which future outlet counts follow on this calibrated family. Identifying a particle’s internal state or a probability law requires additional measurements.

**Transfer to a changed preparation.** Give station 8 one extra unit and let it clear before the same 178-unit diagnostic at 0. All 1,944 preparations now have paying sides outside the original menu. In every case, observer 0 can recognize that its calibration does not apply by entries 18–135. The fixed reader abstained on all 1,944 cases and issued zero incorrect predictions. On 1,799 preparations at least one of the two later six-outlet count vectors actually changed. On the unconditioned seed-1879 opening, 0 excludes every enrolled record at entry 49, on its own receipt clock 120. In both four-unit plans the payment previously collected through outlet 32 goes through 33 instead. This establishes detection of the changed preparation on these trials. Forecasts for the new preparations remain open. [Summary and witness](transfer-summary.json) · [Native experiment](transfer.py) · [1879 records](transfer-1879.json.gz) · [1901 records](transfer-1901.json.gz)

The service rule also predicts the response to the extra grant without fresh calibration on those changed preparations. Reading through entry 161 in two ambiguous cases recovers all 7,776 actual forecasts across the original and altered openings. [Prediction from the old paying sides and the two permitted interventions](model_transfer/README.md)

## Reproduce

Run from this directory with the candidate’s Python environment, NumPy and native compiler. The first two commands verify the readout and the decisive local comparison. The remaining commands independently regenerate the four diagnostic archives and compare their uncompressed contents.

```sh
python3 -I -B bulk_read.py
python3 -I -B bulk_witness.py
python3 -I -B bulk_acquire.py --seed 1879 --dose 16
python3 -I -B bulk_acquire.py --seed 1901 --dose 16
python3 -I -B bulk_acquire.py --seed 1879 --dose 178
python3 -I -B bulk_acquire.py --seed 1901 --dose 178
python3 -I -B transfer.py --seed 1879
python3 -I -B transfer.py --seed 1901
python3 -I -B transfer.py --summary
```
