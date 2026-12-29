# A return at a different station on the physical Level 202 ring

Observer **33358336 received four payments** after 81 grants at **32670726**, the exterior neighbour of a different ring station. Parking the final exterior neighbour, 33358343, reduced that count to zero. Grant 13 made the first crossing. Its funding source began at receipt credit 8, after 28 local entries. The four consecutive payments ended on 33358336's first receipt. [Paid books](physical.json.gz) · [Acquisition and independent receipt decoder](physical.py)

## What forces a detectable crossing?

The measured contact path is **32670726 → 32670723 → 33358340 → 33358343 → 33358336**. The first four stations start with one resident each. When fully served, a station pays once for each arriving or granted surplus. Every three consecutive issues use all three doors. Therefore $N$ admissions at the first station force at least $\lfloor N/3\rfloor$ issues onto the next named contact, from any initial door. Apply this bound successively along the path. At least $\lfloor N/81\rfloor$ payments reach the target. Other incoming payments can only increase that lower bound. This proves that **81 grants suffice**, without fitting a return fraction or requiring a particular grant to take the four-edge path. The detector resolves an individual receipt.

**Preparation and control (2a, 2b).** Use the [six physical addresses and initial twelve doors of the published apparatus](../../../README.md). Every other working exterior station starts with one resident and ready door zero. Park the six ring stations. Admit one fresh surplus at 32670726 and let it travel to first capture before the next admission. Keep all books and advanced doors. In the control, park 33358343 as well. It is the only exterior neighbour of 33358336, so no flight in the control can reach 33358336 before another stop. The funding, preparation and holds are supplied apparatus.

| First capture over the 81 grants | Exterior open | 33358343 parked |
|---|---:|---:|
| At ring stations, in published order | 43, 4, 1, 1, 2, 7 | 42, 0, 0, 1, 2, 7 |
| At the additional hold | 0 | 8 |
| At a physical drain | 23 | 21 |
| Total | 81 | 81 |

On the open history the first crossing followed the named path exactly. Both ends recorded each working payment. For each drain payment, the issuing side identifies the physical neighbour by its port. Its triangle satisfies the physical drain rule and emits no receipt. Reacquisition on two collars surrounding the observed flights gave identical books. Every used contact was present and no payment reached the crop. The reader reconstructs all 7,010 open and 6,898 control payments from the individual notebooks.

The earlier [two-receiver calibration](../TWO_RECEIVERS.md) used independently returning branches. A single receipt at another ring station rules out that description for this connected exterior. Grant 13 starts **at** the exterior neighbour. The experiment supplies no preceding issue from the ring. These measurements belong to this physical-address mounting. The gravity team's separate experiment uses the compact-index preparation, drain prescription and source histories of its own survey. A physical distance, force strength or area would require an independent measurement.

Run `python3 -IBS physical.py` for the archived receipts. Run `python -IB physical.py --acquire` in the reference simulator environment to check both native acquisitions against the archive.
