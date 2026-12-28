# Observer 312 can gain at most one deposited unit

On bounded Level 202 opening 1501, observers 312, 444 and 724 held each incoming unit from a replenished source at 434. The first 377 units reached the same individual outlets on both source placements. Unit 378 gave 312 a receipt on placement 11. On placement 10 a payment left the bounded slice. For **every** dose, however large, changing the source placement can shift at most one unit's worth of the cumulative distribution. This bound follows from a single difference between the paid histories of the two preparations.

**2a · What the detectors record.** Clear placements 10 and 11 and the original illumination (eleven grants at 26 and ten at 144). Until this point every unmarked paid operation reproduces the archived preparation. Use the three homes from the earlier [mutually unordered detector events](../README.md). The new instrument operates **after** those events. Install a hold at each home. Supply unmarked units at 434 one at a time; forward each surplus by ordinary cyclic payments until it reaches a hold or leaves the slice. At the opening of this exposure 434, 312, 444 and 724 read credits 2066, 2038, 2048 and 1938 on their respective journals.

| Units supplied at 434 | Placement | 312 receipts | 444 receipts | 724 receipts | Payments leaving slice |
|---:|---|---:|---:|---:|---:|
| 1 | Both | 0 | 1 | 0 | 0 |
| 16 | Both | 6 | 8 | 1 | 1 |
| 128 | Both | 50 | 51 | 10 | 17 |
| 377 | Both | 145 | 149 | 28 | 55 |
| 378 | 10 | 145 | 149 | 28 | 56 |
| 378 | 11 | 146 | 149 | 28 | 55 |

**2b · Matching the last payment.** On 11, observer 267 issued ticket (267,2,696) and 312 received it at credit 2184. On 10, 312 stayed at credit 2183 and observer 884 issued collector ticket (884,1,151). Each mounted observer issued zero payments during the exposure. The reader pairs the ordered issues and receipts at every internal door, counts outgoing collector tickets and balances every home. One direct grant at each hold paid one task when enabled. In a separate control with the holds removed, the first grant at 434 cleared to the collector on both placements. Code marks were zero throughout. [Full readings](readings.json) · [Native local journals](books.json.gz)

## Why the difference stays bounded

Every working home starts the mounted exposure with one resident unit. From the paid books, reconstruct its next door by rotating once per issue. **Only observer 3 has a different next door.** On placement 10 it points at side 2, whose payee is 0. Issuing one payment there rotates it to side 0, its opening orientation on 11. Every subsequent unmarked forwarding choice depends only on the funded surplus, these doors and the fixed holds. Earlier receipt dates and absolute ticket numbers remain part of the observers' histories.

Compare two experiments with N ordinary grants at 434 and one additional grant. On 10 give the additional unit to 3 and let 3 pay first. On 11 give it to 0. At this point the two runs have exactly the same surplus and next doors; the extra issue on 10 was internal. They therefore deliver identical totals to the four outlets. Move the additional grant to the end in each run. The finite settlement theorem preserves every forwarding-door count for this reordering of grants and payments from the same opening. In applying it, terminate a payment at any held home or the collector and retain the identity of the issuing door. Every working home has a path to an outlet, which the replay checks on the archived wiring. A single-unit walk must terminate: any home visited infinitely often uses every door infinitely often, including the successive steps of a path to an outlet. [Settlement and grant-order theorem, `work_final_eq`](../../../../../../../../../../../../Lean/ObserverPatchHolography/PayRule/Settlement.lean)

Write C₁₀(N) and C₁₁(N) for the four outlet counts before the extra grant. Each additional unit terminates at exactly one outlet, so there are unit vectors e and f with **C₁₀(N) + e = C₁₁(N) + f**. Each individual count differs by at most one. The total variation distance between the two normalized outlet distributions is at most 1/N for N positive. A limiting distribution exists here because repeated identical grants on finitely many door positions eventually repeat a cycle. The two limits agree. No fitted angular weights, signal speed or timing conversion enter the bound.

The first five doses were fixed before running. After dose 128, an independent replay forecast the first different individual outlet at 378. The held native run returned those endpoints. Adding the extra grant at 3 on 10 delivered one unit to 312; at 0 on 11 it delivered one to the collector. Both augmented totals were (146, 149, 28, 56). This attains the one-unit bound before compensation. [Enrollment and forecast](PLAN.md)

A measured difference in **deposited work** therefore survives removing passive mark duplication. This particular fixed mount also rules out a persistent change in capture fraction between the two source preparations. Interpreting it as transverse focusing still needs an independent calibration of the physical directions and widths sampled at emission and reception, plus control of transmission. The proof covers the bounded opening and these preparations with unmarked cyclic forwarding, the same absorbing contacts and the same probe grants. The held outlets and supplied grants describe the apparatus.

Run `python3 -I -S -B verify_deposits.py` to replay both [archived books](books.json.gz) with the standard library. Run `python3 -I -B measure.py` to regenerate them with the native payments, NumPy and a C compiler.
