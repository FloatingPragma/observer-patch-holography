# Can a detector read the parked charge signature while the unit is moving?

Station 31 receives exactly the same payment after a release at station 11 or at station 30. Its entire own history agrees through entry 156, at credit 77. Station 18 sends side 1, ticket 32, carrying the reported clock pair (101, 99) in both cases. Comparing station 18’s book resolves this particular ambiguity. Immediately before paying, it received a unit at its own credit 92 from 11 in one run and from 17 in the other. The difference survives at the upstream detector. [Recorded flights](../downstream/flights.json.gz) · [Five replay frames](replay.json)

**On this opening, no source-dependent label is readable by a single receiver at every neutral handoff.** This conclusion covers arbitrary deterministic functions of the retained records specified below. Even two endpoints together cannot recover *any* of the ten additive parked bits, or any nonzero combination of them, at every eligible handoff. They can distinguish a release at station 11 from the other 36 releases if they have a table calibrated on this entire menu. The latter is an instrument-specific distinction. [Exact equality witnesses](results.json)

## What was measured

**1 · Substrate.** Use the archived seed-1597 whole Level 0 settlement and the same 37 independently funded releases as the downstream experiment. Each run starts with one resident per working station and has one surplus until collection. The paired issue and receipt records identify 1,637 payments including the 37 final collector payments. The donor-4 flight was outside the archived menu. [Opening and identities](../downstream/opening.json.gz) · [Native acquisition and funding checks](../downstream/README.md)

**2a · Observer measurement.** Calibrate the *closing* response from the original geometry and the ten parities of the last directions paid. On each of these same 37 flights the last directions were reconstructed directly from the paid words and compared with the common cold books. All 37 closing signatures were distinct and matched the previously calibrated donor values. The scalar used in the original downstream experiment is the combination with binary mask 60 in the registered basis. [Paid calibration and signed-word decoder](../../openwave/charge/check_halves.py) · [Registered parity basis](../../openwave/charge/certificate.json)

Now ask what a working receiver could report **during** a flight without being told its donor. We give it every archived issue and receipt in its own book from the common opening to that receipt, including direction, both ticket addresses, ordinal, payload, recorded clock values, retained pages and direct-contact reports. We allow even the local stock and hand snapshots. At a two-station interrogation the issuer and receiver pool their own prefixes up to that same payment. The donor cannot act as the detector in that trial. The experimenter uses unique funding to match the paths. The readout receives neither the grant address nor the path length. The same station must use the same readout wherever identical records recur. [Observation rule and equality certificates](check.py)

| Records allowed per handoff | Eligible receipts | Distinct record sequences | Directly tied pairs of sources | Source classes distinguishable at every eligible receipt |
| --- | ---: | ---: | ---: | --- |
| Receiver’s own | 1,514 | 772 | 210 | All 37 in one class |
| Issuer and receiver together | 1,395 | 788 | 148 | Station 11 alone, all other 36 together |

Every enrolled source had eligible readings on both instruments. These are exact counts from a fixed menu. The denominators differ because the joint test also excludes payments issued by the donor.

## Why equal records establish the bound

**2b · Agreement across observers.** Suppose the identified surplus has a source-dependent scalar and each eligible detector can read that same scalar on every transfer. When two source preparations produce identical records at any one such detector, that detector must give them the same scalar. This equality holds even if their records differ elsewhere. Join donor pairs when such an equality occurs. All donors connected by a chain must share one answer. Conversely, assigning one answer per connected component defines a consistent lookup on every encountered record. This proves the exact bound on this menu.

For example, donors 3 and 9 leave parked signatures 613 and 929. Station 21 receives the same ticket from 6 in both flights, side 1, ordinal 33, at its own entry 160, credit 79. Receiver records also tie donors 9 and 2 at station 17, then 2 and 30 at station 3, then 30 and 11 at station 31. Thus a stable label must equate 3 and 11 even though the two flights have no matching receiver prefix directly. The deposited certificate includes a spanning tree of these equalities for each component, with both credited tickets, plus the longest shortest chain. Exhaustively evaluating the 1,023 nonzero linear combinations of the ten parked bits yields no combination constant on all the required equalities. [Tickets and complete component certificates](results.json)

## When the receiver can abstain

Station 1 receives side 2, ticket 34 from station 2 at its own credit 101 in two trials. The clock report is (102, 99) for a release at 19, and (101, 100) for a release at 31. The two full books select opposite parked scalar values on the enumerated menu. A receiver sometimes sees a real difference, even on the same directed ticket and at the same clock reading.

Using the complete menu as a lookup, the single receiver can determine this particular scalar on **576 of 1,514** readings. On 938, opposite values give the identical local evidence. Of the 576 determinate readings, 68 recur across more than one possible donor. Holding each donor out in turn tests the limit of this calibration. Answer only if another donor produced the exact same local book and all such calibrators gave the same scalar. The receiver gives 68 correct answers and 243 wrong ones and abstains on 1,203. The corresponding joint-reader counts are 62 correct, 237 wrong and 1,096 abstentions. These are counts of encounters, not independent estimates of particle probabilities. [Readout and withheld-source calculation](check.py)

## Implications for OW-01 and OW-04

Single funding allows the observers to follow the released surplus through its recorded payments. The result rules out identifying its locally measurable, conserved, source-dependent response with the parked parities on these histories. A common electric charge for all singles, an electrically neutral surplus, and an origin-dependent change in the surrounding records still fit. Choosing between those accounts requires a separately calibrated electric probe and a separation or recombination comparison on the same free excitation. Other local instruments can have extra inputs or fund additional interactions. [Original charge and free-flight measurements](../../openwave/MEASUREMENTS.md)

Run `python3 -I -S -B check.py` here with Python 3.10 or later. It verifies every archived single-unit flight against the opening and both payment records, remeasures the parked signatures, rebuilds the equality classes by exact field comparisons, and checks both published JSON files. [Protocol](PLAN.md) · [Results](results.json) · [Replay](replay.json)

[Replay this comparison in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=moving-response)
