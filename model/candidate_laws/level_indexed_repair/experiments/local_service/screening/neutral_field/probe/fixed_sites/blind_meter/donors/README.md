# Which of 38 stations received the hidden grant?

A follow-up read all eight ternary channels on the same roster. It distinguishes every zero-, one- and two-grant preparation and exhibits the first directional receipt separating the measured single/pair control. [Source-count experiment and theorem](pair/README.md)

Pooled probe records identified **all 38 single donors and the blank**, using the same ten binary inventory readings commissioned on earlier openings. The selected residue modulo six alone gave five distinct answers. On fresh Level 0 opening 6252 the laboratory ran all 39 preparations consecutively on one bank. Only the source windows and funding labels were sealed. Station 26 supplied the before and after probes, and each working station reported its own last pre-source and first post-source paid sides. [Registered protocol](PLAN.md) · [Predictions fixed before acquisition](forecasts.json) · [Probe-only records](books.json.gz)

| Source revealed afterward | Ten-bit word as an integer | Signed ternary | Selected residue modulo six | Compatible binary calibrations reporting odd |
|---|---:|---:|---:|---:|
| Blank | 0 | 0 | 0 | 0 of 64 |
| One grant at 22 | 132 | −1 | 5 | 64 of 64 |
| One grant at 28 | 4 | +1 | 1 | 64 of 64 |
| One grant at 33 | 640 | 0 | 0 | 0 of 64 |
| One grant at 35 | 128 | 0 | 0 | 0 of 64 |
| One grant at 37 | 512 | 0 | 0 | 0 of 64 |

Before opening the key, the reader computed the ten bits and the ternary reading for each trial. All 39 matched their forecasts. The 478 probes recorded 12,897 working payments, checked at both ends, and one outbound collector ticket per probe. Full coverage took two to ten probes per scan. Of the 1,024 grounded binary calibrations on this roster, 64 give an odd reading at all four reference sites 22, 28, 26 and 30. Those 64 unanimously predict even at 33, 35 and 37. On each remaining donor outside those seven, 32 predict odd and 32 predict even. [Decoded readings and ticket totals](readings.json) · [Source key and receipts](sealed.json.gz) · [Binary calibration](../signed_parity.py)

**The identification depends on the source menu.** If two different stations may each receive one unit, **36 of the 703 unordered pairs** give the complete binary and ternary reading of a single donor. For example, one grant at 33 gives word 640 and ternary 0. One at 35 and one at 37 also give $128\mathbin{\mathrm{XOR}}512=640$ and ternary $0+0=0$. The single-donor values were measured. The pair results follow by additivity and enumeration of the measured signatures. An independently selected probe reading would be needed to distinguish these sources outside the one-donor menu. The measured inventory and the equal-splitting theorem refer to these native observables. [All predicted pair matches](readings.json) · [Additivity proof](../Scan.lean)

Run `python3 -IBS forecast.py` to reproduce the enrollment from the earlier chart. Run `python3 -IBS read.py --blind-only` for probe-only readings or `python3 -IBS read.py` to verify them against the source key. With the native dependencies installed, `python3 -IB acquire.py` repeats the full preparation. [Acquisition](acquire.py) · [Verifier](read.py)
