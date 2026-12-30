# Can one source grant change the reading without a remote command?

**Yes during preparation. The difference is gone after the full drive.** Move one grant between two adjacent workers after 71 common grants. Both send the payment through the same exit. Every book outside the source agrees except at two separate detectors. On Level 202 they are 3785238 and 3693574. Each sees a second receipt before issuing in one run and after issuing in the other.

The [earlier crossover](../turns/controller_crossover/README.md) measured a reversal purchased by external drives at two auxiliary rings. Here only the source is driven. Its complete central and return tapes give identical final releases. The intermediate differences tell the receivers about the preparation. Neither experiment demonstrates a spin of the travelling product.

## 2a · Releasing from the same bank

Use level-indexed repair v0.1. The final law remains open. On the first [six-exit source](FAN.md) at each level, begin with a resident at each worker, ready to pay its predecessor. Empty each first relay. Give worker 2 a single grant 27 times, collecting each exit at settlement. This takes 84 payments and reaches setting 001011.

From the earlier disconnected experiments take the two lists of 184 source donors. The apparatus omits the pilots, both auxiliary drives and the old final survey. Stop after the chosen number of grants, again collecting each exit at settlement. Give the six relays one resident each and the six workers one additional unit each. This identical release costs 304 payments. The two panels report whether a second receipt preceded the first issue. No hands, books or service lanes are reset.

| Cut in donor list | Central payments | Return payments | Central report | Return report |
| ---: | ---: | ---: | --- | --- |
| 72 | 218 | 217 | 000010 | 000000 |
| 87 | 264 | 264 | 001000 | 001000 |
| 155 | 466 | 466 | 010000 | 001010 |
| 165 | 498 | 498 | 010000 | 001000 |
| 184 | 552 | 552 | 101011 | 101011 |

Payments in the table cover just the prefix. The cut is a supplied preparation, measured in grants. Neither a grant nor a service visit is a unit of proper time.

## 2b · Locating the difference

At cut 72 each first relay has collected the same number in both runs. Remove the first occurrence of worker 5 from the central list of 72. Use these 71 grants in order on both preparations, then fund 5 or 4. In both runs worker 4 pays the last exit. Funding 5 first adds one payment from 5 to 4. The exit sequence is identical, and the same two reports differ as before.

| Level | Panel one | Panel two |
| ---: | ---: | ---: |
| 3 | 4 | 122 |
| 4 | 6250 | 6532 |
| 5 | 24334 | 12934 |
| 202 | 3785238 | 3693574 |

These are all the registers outside the ring with differing books, for the original comparison and the one-grant change. With ascending priority, 3785238 records 03 05 00 01 against 03 00 05 01. At 3693574 the bytes are 03 04 01 02 against 04 01 03 02. Codes 0 through 2 are issues and 3 through 5 are receipts. Both detectors retain the same counts in both runs. The binary reports also agree between panels with reversed priority.

At cut 155 the prefixes have equal cost and end at the same exit, 5. Their donor allocations still differ. The records do not distinguish a memory of the command from a response to that allocation.

## 1 · The service control

At 165 repeat the one-grant construction, replacing worker 5 with 2. That replacement has precisely the same donor counts and final doors as the original return prefix. The final exit changes from 1 to 2. Service therefore resumes in the other lane. Both panels now report **010011** instead of **001000**. The first detector of a fresh release on lane 0 and a release continuing on lane 1 need not give the same reading even with the same doors.

At 184 the two original lists each pay workers 0 through 5 respectively 8, 8, 66, 8, 8 and 86 grants. Both reach the same doors and resume in the same lane. Reversing either list preserves the release too. Earlier source books differ. The service reads the restored doors and balances and the empty masks, so those histories cannot affect the same continuation.

## Reproduction

[Prospective cuts](CUT_PLAN.md) · [Continuous service](cut_acquire.py) · [All books](cuts.json.gz) · [Independent replay](cuts.py)

Run `python -IBS cuts.py` here. The reader takes the earlier donor lists and the contacts in the [survey archive](fan.json.gz), follows the grants and consumes every byte through the release. Run `python -IB cut_acquire.py` with NumPy and a C11 compiler to repeat the service. Archive SHA-256 is `023ace0046e1d4beed27548646378509b1db383cd76ad373c903db739c021229`.

All 16 preparations match on both priorities at all four levels. The 128 deterministic trials include complete spheres at Levels 3 through 5. At Level 202 the one-contact and two-contact collars agree. The aperture and all recipients lie inside the named apparatus. No exterior worker has a surplus or receives any payment.
