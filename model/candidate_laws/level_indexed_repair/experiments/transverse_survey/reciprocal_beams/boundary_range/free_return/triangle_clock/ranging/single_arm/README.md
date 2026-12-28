# Which single target answered observer 47?

Observer 47 could name all four blinded records at its twenty-fourth reference receipt. The rule was calibrated on sixteen matched quartets at opening 1501. It identified the 13-only and 51-only records in **all sixteen quartets on each of the two reserved openings**, 1502 and 1503. Each trial compares four calls with the same source, request and funding reserved for the apparatus. Enabling a target lets it admit its nine-unit reply when its own detector triggers. The remote owners’ fund admissions establish the true labels for checking the result. Only 47’s own door-by-door receipt order enters the identification. [Calibration](training.json) · [Held check](readings.json)

After the ninth mark, 47 counts the receipts it has had from its two neighbours, 26 and 30, at each reference mark. Across the four calls, the cumulative counts of the record with neither responder lie below both singles, and the record with both responders lies above both. To name an extreme, require its counts to be weakly ordered on both doors at every mark and strictly ordered somewhere against each other record.

Compare the two middle records at every mark. Give the first a point whenever it ranks higher on door 26, subtract a point whenever it ranks lower, and reverse that scoring on door 30. Equal counts contribute zero. At 1501 the positive total consistently named the 13-only record. The same orientation worked at mark 24 on both reserved openings. The reader permutes the four inputs in all 24 orders for each quartet.

| Result at 47 | Calibration 1501 | Reserved 1502 | Reserved 1503 |
|---|---:|---:|---:|
| All four named correctly at mark 13 | 16/16 | 0/16 | 0/16 |
| All four named correctly at mark 24 | 16/16 | 16/16 | 16/16 |
| First-excess door order names both singles | 16/16 | 10/16 | 16/16 |

At mark 13 all held quartets still lacked two distinct extremes. The first-excess shortcut tied on six of the 1502 placements. Waiting for the later comparisons retained information those shortcuts discarded. The result concerns matched calls. The arm identities let 47 compare the right records. Converting their timings to proper ranges or transverse area still requires a physical calibration.

Replay with standard-library Python. `python3 -ISB identify.py --training-only` reconstructs 1501 alone and `python3 -ISB identify.py` freezes its rule before reading the two held archives. Both use the registered native two-target call journals in the parent directory.
