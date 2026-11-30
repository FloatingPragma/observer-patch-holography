# Authenticated ranging depends on the enabled surface route

On three fixed pairs of surveyed stations, redirecting the signal through a different home gateway changes its authenticated range. Parking the intermediate owners yields zero distant replies, while a neighboring owner still returns its private key through the same terminal-only instrument. The range and material receipts cover the documented ports and gateways of the two finite archive windows and the intact 320-owner board. [Design](DESIGN.md) · [Verified addresses, booking banks and range counts](records.json)

| Observer preparation | Keyed half return, open | Keyed half return, diverted | Retained-marker mean half return, open / diverted |
| --- | ---: | ---: | ---: |
| 320-owner board, charge source 0 and rotor 27 | 5 | 19 | 10.00 / 38.00 |
| Level-13 formation records, owners 31808 and 30337 | 9 | 23 | 18.00 / 45.99 |
| Level-202 native cut, center and owner center minus 333 | 6 | 14 | 12.00 / 27.97 |

Both instruments count their own offers. The echo relays a decoded bit through a bank of paired comparisons at each contact. The target XORs that bit with its independent key only on receipt. The separate material clock reads the first committed arrival at each path stop, keeping all waits. A retained comparison of opposite-sector stocks has four equal joint probabilities for the sign and destination. On the enrolled path, where each stop keeps offering the same edge until commitment, a one-half transfer probability gives two offers per move in expectation. Each station's cumulative time histogram agrees with the independently calculated stopped law within the simultaneous 99% count allowances. The table rounds the mean of the two station estimates. These clock comparisons establish a route-length reading for the commissioned apparatus.

Each of the two simulated stations per carrier retains 65,536 launches per setting. Across the three carriers they record **393,216 distant erasures** under the terminal-only cut and **392,835 correct adjacent-owner replies** under the same cut. All successful echoes on the open, diverted and adjacent arms have the correct key. Blind one-bit guesses land between 49.85% and 50.15% agreement across stations. The level-13 route labels and nine utilized reciprocal gateway records come from the USB formation archive. The level-202 route labels and all 48 posted eight-shot banks on each of six utilized gateways agree at both pilot endpoints. Independently, the center history agrees with the first 48 sweeps of the 1,000-sweep export.

The terminal-only booking graph has a home component of exactly 12 ports in each comparison. Every enabled step from that component keeps an itinerary within it, so no finite chain of enabled bookings leads to the distant key. Independent home replies therefore have at most chance key agreement on accepted trials. This implication and the adjacent control identify what a bypass must add to the apparatus. No absolute spatial length was used in the cut. For the charge preparation at port 0 the finite surface work forecast still applies at port 27 on its registered source schedule. An interior work forecast needs a separately identified receiver with a keyed return outside the tested relay routes and its own physical range calibration. [Finite cut and guessing implications](TerminalCut.lean) · [Surface source and work](../independent_rod/README.md#a-material-ruler-at-the-same-charge-ports)

Run from the repository root with the level-13 USB formation directory, the certified 100,234-owner pilot files and the 1,000-sweep central record. [Archive locations](../../../../../../docs/research/LSS202_DATA.md)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_20.relay_cut \
  "$USB" "$PILOT/pilot.records.npz" "$PILOT/pilot.topology.npz" "$LONG/center.records.json"
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_20/relay_cut/TerminalCut.lean)
```
