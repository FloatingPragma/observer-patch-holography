# Reciprocal Seam complete-sphere runs

The December 3 electric release archives contain the full native preparation and the completed versioned journals of all observers at that level. The native seed is 2026120113. The schedule executes every local comparison against the required previous immutable versions. The scheduler visits owners in address order within each version. A separate decoder checks every acquired sharp value, supplying port and version against the enrolled geometry. The two smaller spheres also have direct ascending and descending asynchronous controls. All four complete compressed files matched byte for byte in the independent local and AWS runs. [Run manifest, counts and digests](manifest.json)

| Full sphere | Observers | Productive journal updates | Median / maximum per observer | Updates with necessary inputs from multiple ports | Complete archive |
|---|---:|---:|---:|---:|---|
| Level 1 | 80 | 898 | 11 / 13 | 737 | [Level 1 records](level1-seed2026120113.npz) |
| Level 2 | 320 | 7,540 | 23 / 28 | 6,287 | [Level 2 records](level2-seed2026120113.npz) |
| Level 3 | 1,280 | 58,518 | 46 / 50 | 50,835 | [Level 3 records](level3-seed2026120113.npz) |
| Level 4 | 5,120 | 458,034 | 89 / 99 | 410,472 | [Level 4 records](level4-seed2026120113.npz) |

At Level 4 seven isolated observers sealed after their originals. The remaining 5,113 formed one enrolled component. Together they recorded 26,142,776 reachable owner–origin pairs, including their own initial readings. Each observer signs one final closure after its productive updates.

Here are commands for reading observer 0's third version, verifying every journal in that archive, and regenerating the four runs. Run them from the RER root. The generator accepts a hash-verified detector table via `--table`.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.runs.replay read model/candidate_laws/reciprocal_seam/runs/level2-seed2026120113.npz 0 3
python3 -B -m model.candidate_laws.reciprocal_seam.runs.replay verify model/candidate_laws/reciprocal_seam/runs/level2-seed2026120113.npz
python3 -B -m model.candidate_laws.reciprocal_seam.runs.replay generate --output model/candidate_laws/reciprocal_seam/openwave/flux_settling_20261203/temp/replay
```

## Record format

The NPZ files contain ordinary NumPy arrays and can be opened with `numpy.load(path, allow_pickle=False)`. The native source arrays are `neighbors` (uint32), `reverse` and `mouths` (uint8), and `primary_rows` (uint8, 48 columns). The latter contains the complete current material record, including the terminal assay that traces over electric flux. Each archive also has an int8 `electric[owner, 8]` array on the matched sharp shot zero. Columns 0–2 are primary outward field changes, columns 3–4 the booked idle exchange and its inverse, columns 5–6 initial and settled charge, and column 7 the booked native slot. Charges and flux changes use thirds of e. Missing comparisons use −128. The verifier regenerates the sharp outcomes from the sealed seed and checks every enrolled transfer. [Electric measurements](../coupled/ELECTRIC_READERS.md) `level` and `seed` are scalar arrays. [Native row schema](../coupled/row_schema.json)

The uint16 array `first_receipts[receiver, origin]` records the receiver's first acquisition of that origin's sharp value. Word 65535 means that the origin lies outside the receiver's enrolled component. For every other word, shifting right four bits gives the version. Bits 2–3 give the acquired value (0, 1 or 2) and bits 0–1 give the receiver's native slot. Slot 3 denotes its own original reading at version zero. At a positive version r, the supplier is the neighbor at that slot and the supplying version is r−1. All entries with the same version make one journal update. The first version after the last productive entry is the seal. The prior versions, acquired values and deterministic tie choices thus remain recoverable from the archived comparisons. [Scheduled simulation](scheduled.cpp) · [Decoder and verifier](replay.py)

The manifest's joint-reading counts distinguish updates using several ports from updates for which distinct inputs were available exclusively through different ports at the required version. Each example identifies the receiving version and its separate returning values. The depth measures recorded information transfer across enrolled gateways. Its physical duration needs an observer-clock calibration.

The registered Level 202 radius-7,904 slice has 93,721,681 reporting owners. Its compact receipts, conditional detector survey, longest supplier route and independent comparison of the full downloaded archive are deposited together. The journal itself can be read on demand by its registered SHA-256. [Radius-7,904 archive and reproducible checks](level202-r7904/README.md)

## Complete Level 13 electric settlement

All 1,342,177,280 owners have a 48-byte material record and an 8-byte matched sharp electric record. The observer-wide census covers the first two journal comparisons. The complete selected journal belongs to observer 0. The independent decoder read all 1,338,637,098 distinct origin records and checked the 49,151 successive handoffs in its longest supplying route. Observer 0 sealed at version 49,152. [Material and electric digests](level13-material-identity.json) · [Native registry](level13-manifest.json) · [Observer 0](level13-observer0.json) · [Fleet prefix](level13-all-observers-prefix.json) · [Independent decoded evidence](level13-selected-journal-verification.json)

The calibrated material-only idle reader recorded opposite signs in 5,843 of 11,501 X comparisons, 5,760 of 11,463 Y comparisons and all 11,552 Z comparisons. Across 34,524,431 held signed trials the most-enrolled chart was 30. Its 12-by-24 positive-minus-negative blade response had at least ten independently resolved directions in the corrected arm and three in the raw arm, using simultaneous 95% coverage for both arms. [Signed detector counts and conditional calibration](level13-signed-detector/signed-detector-summary.json) · [Binned observations](level13-signed-detector/signed-detector-counts.npz)

Download the complete compressed journal to external storage. The registered file is 784,296,777 bytes with SHA-256 `eedb40edae99cf06d1c438696327cc8ebb7b75fe30c8a48b33239932c2864e95`. To verify it against the registered sphere use the following command from the RER root. [Download the selected journal](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level13/level13-observer0-journal.npz) · [Full public registry](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level13/manifest.json)

```sh
runs=model/candidate_laws/reciprocal_seam/runs
python3 -B -m model.candidate_laws.reciprocal_seam.runs.verify_slice_journal \
  "$runs/level13-observer0.json" "/path/on/external-disk/level13-observer0-journal.npz" \
  --route "$runs/level13-observer0-route.txt.gz" --sphere-manifest "$runs/level13-manifest.json" \
  --sphere-prefix "$runs/level13-all-observers-prefix.json"
```
