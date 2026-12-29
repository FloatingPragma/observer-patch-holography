# Where the two units go

Observers 0 and 7 distinguish three paired releases during flight. After those very flights, 130 stations can be queried for the funds left in their local registers. Every pair leaves exactly two recoverable units above the pilot-only reading. The deposits retain the starting separation as a **spatial** distinction. [Clock comparison](../README.md) · [Registered controls](PLAN.md) · [Acquired books](books.json.gz)

| Second unit’s starting offset behind 0 | Deposits with both pilots shut | Deposits with both pilots open |
| --- | --- | --- |
| 0 directed contacts | 3, 76 | 3, 18, 47, 76 |
| 2 directed contacts | 3, 119 | 3, 18, 47, 119 |
| 4 directed contacts | 3, 49 | 3, 18, 47, 49 |
| Pilots alone | none | 3, 47 |

Numbers in the table index the same commissioned stations in all runs. Station 3 in this table is physical register 7. The three distinguishing stations 76, 119 and 49 have physical addresses \(4F+6, 8F+7, 2F+7\), respectively, with \(F=4^{202}\). The table holds under either receiver priority and both pilot lengths. Single-source controls explain the separated rows by addition at each site. With both units launched from 0 the superposed solo predictions miss one deposit and predict an extra one elsewhere. All trials clear without a collector debit during either the flight or the query. [Station map and per-run readings](readings.json)

The 19 parked stations and their four-contact working neighborhood select the detector before the flights. The simultaneous query deposits one unit at each of the 130 initially vacant stations. Every queried station then clears with exactly one unit. Its **number of new issues minus its number of new receipts** therefore equals its stock just before the query, even when other interrogated stations pay into it. The reader matches both ends of the working payments. A second accounting from the entire flight reconstructs every deposit independently. Direct placements of one and two units and a separately routed second release check the instrument.

Both physical collars reproduce all 80 settings, including the original 40 overlapping clock prefixes. The reader pairs 1,060 flight payments and 9,876 query payments. Under an energy calibration that assigns the same rest energy per recoverable unit, all three preparations would have the same rest energy. A site-dependent weight could fit three different readings by hand. An independent rest-frame instrument and evidence that the measured object carries a common electric charge and spin remain necessary to identify a lepton spectrum.

## A task at one common receiver

[Crossing each deposit with each of three probe donors](collision/README.md) yields an outgoing payment on all nine settings. A single-bit readout selects three matches, which move when the probe alphabet is changed.

The distinguishing deposits can be compared without assigning different work weights to different arrival sites.

Can the distinguishing deposit perform the same task after capture, even when the work is read at the very same address? Physical guides were parked beyond the three measured capture sites. Every earlier flight word through clearance agreed with the inventory experiment. Each run then queried a chosen subset of the three sites by depositing one unit at each selected site. The three routes use 6, 3 and 7 transfers. They share the last physical payer, register \(8F+29\), and receiver, register \(8F+18\). The receiver starts empty. A final fixed grant there tests whether it can perform one task for the independent payee at \(8F+23\).

| Query after the flight | Common receiver | Payee after the final grant |
| --- | --- | --- |
| All three sites, any paired preparation | One receipt from the last payer at credit 1 | One receipt from the receiver at credit 1 |
| Only sites missing the distinguishing deposit | Empty book | Empty book |
| Pilots alone, any subset of sites | Empty book | Empty book |
| Direct single deposit at a distinguishing site | Same response as its paired preparation for all eight choices | Same response for all eight choices |

All 56 openings were tested with all eight subsets, on each of the two collars. The 448 readings include 1,024 paired guide payments and 192 completed tasks. In each positive case the receiver’s book is `05 01` and the payee’s is `04`. These are independently checked contacts. All three preparations perform exactly the same work on this meter despite the different guide lengths and original clock readings. A mass spectrum would need a physical reading that can distinguish their rest energies, with guide and detector work accounted for. [Held plan](PLAN.md#held-transfer-to-one-work-receiver) · [Transfer books](transfer-books.json.gz) · [Receiver and payee checker](read_transfer.py)

Run `python3 -I -S -B read.py` and `python3 -I -S -B read_transfer.py` to check both experiments from the notebooks. Run `python3 -B inventory.py` and `python3 -B transfer.py` for the native replays on both collars. [Inventory acquisition](inventory.py) · [Common receiver acquisition](transfer.py)

## Where a missing and an added unit are recovered

At the same emitter 0, compare zero, one and two extra grants on an otherwise identical opening. With one grant as the reference, a withheld grant removes one recoverable unit and an added grant contributes one. Determine each location by querying the sites after clearance, with the missing unit measured on the reference arm where it is present. Two pilot switches can independently change the background. [Forecast entered before the individual pilot runs](PLAN.md#held-sign-and-field-setting-comparison) · [48 exposures](signed-books.json.gz)

| Pilot paying 7 | Neither | Payer 2 alone | Payer 4 alone | Both |
| --- | ---: | ---: | ---: | ---: |
| Site of missing unit, detector index | 3 | 47 | **18** | 18 |
| Site of added unit, detector index | 76 | 76 | 76 | 76 |

The pilot-count forecast predicted site 47 for either single pilot. It failed for payer 4 at both lengths and priorities. The difference has an independent local witness. With one grant at 0, receiver 7 pays 2 after its receipt from 0 in both single-pilot runs. With pilot 4, station 2 pays 7 back, 7 then pays 4, and the extra deposit reaches physical register 30 (index 18). With pilot 2 there is no return to 7. Its extra deposit reaches \(2F+5\) (index 47). Which relay has already paid changes the outcome even though each pilot alone fills the same first vacancy. The 24 overlapping settings exactly reproduce the earlier inventory runs.

For any fixed scalar calibration on the four possible deposit sites, every displacement of the added unit is zero. Even allowing different positive gains, requiring an opposite displacement of the missing unit forces the readings at indices 3, 47 and 18 to be equal. All admitted deflections on this instrument are then zero. A detector can instead distinguish the changing location of the missing deposit, and the independent work meter can detect the added unit at 76. These two preparations are signed relative to a one-grant reference. An electric-field calibration and a carried electric charge still need independent evidence.

Run `python3 -I -S -B signed_pilots.py` to check all recovered locations and the return at 7. Run `python3 -B signed_pilots.py --acquire` to replay both physical collars. [Reader and acquisition](signed_pilots.py)
