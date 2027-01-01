# One observer starts a comparison of 207 clocks

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202, seed 1477.** Observer 233 starts a train of payments. Each of 207 observers reports the first two intakes it closes. The books show **837 matched payments on 279 contacts**. They determine one common interval for these observers if each directed contact repeats its delay between closes. No shared origin or clock rate is prescribed.

Transferring the **sums around circuits** to the earlier purchase then determines every earlier consecutive interval in the comparison, up to a common scale per purchase. This transfer is the open premise. A change of handling with load can break it.

[Earlier signed books](../../CLOCK.md#what-was-measured) · [Fork plan](PLAN.md) · [Train plan](WAVE.md) · [Timing proof](PROOF.md) · [Replay](check.py)

## What 233 can do on its own

Observer 233 starts empty. Count its receipts from the cut at observer 18’s credit 57. A and B use the two moved purchases. Each leaves the same eleven signed entries at 233. Other records can distinguish the purchases, including a [report from 2](../marks/README.md).

At its **sixth receipt**, 233 can ask for extra units. All the original signed books remain prefixes in these experiments. We checked every increment from 1 through 12. **Twelve is the first grant here to determine where receipt 4 fell between 3 and 5.** The inferred split is six rounds, then four. This uses the subsequent matched payments to estimate earlier delays. The choice made at receipt 6 cannot change receipt 4.

| Extra units at 233 | Earlier gaps determined on A, of 3,616 | On B, of 3,586 | Four intervals at 233, A | Four intervals at 233, B |
|---|---:|---:|---|---|
| 0 | 2,903 | 2,899 | ?, ?, ?, ? | ?, ?, ?, ? |
| 12 | 2,917 | 2,913 | ?, 6, 4, ? | ?, 6, 4, ? |
| 40 | 3,101 | 3,025 | 24, 6, 4, 93 | 24, 6, 4, ? |
| 320 | 3,378 | 3,317 | 24, 6, 4, 93 | 24, 6, 4, 88 |

Each entry is forced over **all** positive repeatable intake delays fitting that extended purchase. A question mark leaves different elapsed ratios possible. The columns give the consecutive intervals from receipt 2 through receipt 6 in units of the round on 0–5. Observer 233 can use one tenth of its own interval from 3 to 5 as the same unit. After 320 extra units, 110’s two ratios to its interval from 21 to 22 are 39 and 1 on A, 36 and 1 on B, for closes 28 through 30. The two experiments have separate calibrations. Neither requires agreement on the last gap at 233.

An [alternative seven-unit test](PROOF.md#three-returns) shows the split directly with three immediate returns to 186. With this exact split, a freely evolving three-level clock cannot give perfect cyclic labels for all three launches at stops 3, 4 and 5. **Six dimensions are necessary and sufficient for those three stops** under the [isolated clock hypothesis](PROOF.md#how-much-clock-memory). The native count advances on receipt. This dimension claim concerns its proposed uninterrupted representation.

## What changes when the other observers answer

Return to the original A or B, with no intervention at receipt 6. After clearance register the 207 workers with an earlier identified intake close. Launch three units at 233. At each participant’s first two new intakes, top up the payments received to three. A worker receiving two asks for one extra unit. A worker receiving three asks for none. Participants keep their own records and pay through the original cyclic doors. The choice of laboratory response and the funding are supplied.

This uses 382 units including the launch. On every contact one participant’s first close pays into the other’s first close, receives its return through the second close and pays back into the other’s second close. These are the three matches per contact. The [proof](PROOF.md#two-stops-on-each-clock) cancels the two origins. Only the interval between each observer’s own two closes enters.

With only the first top-up per observer the cost is 340 units. Two contacts lose a match. Reading only the first two closes now leaves 22 earlier intervals ambiguous on each purchase, including 112’s interval from 28 to 29. Reading the later matches through clearance recovers all the earlier intervals as well.

## Which part of this calibration can move with the load?

For example, the interval from 10 to 11 at observer 4 is ten rounds on A and nine on B under full transfer. **Even transferring every available two-way round leaves this particular interval ambiguous.** Signed sums around longer circuits matter too.

| Independent comparisons needed to fix all earlier ratios | A | B |
|---|---:|---:|
| Independent two-way rounds available to add | 75 | 74 |
| Earlier intervals still ambiguous after all those rounds | 178 | 147 |
| Additional independent signed circuit sums needed | 26 | 24 |

An observer-specific change of origin between the experiments is harmless. Different changes on different routes to the same observer can change the predicted reading. The table counts independent linear conditions after fixing a unit. A message could carry several such conditions.

**Why agreement of two continuations is insufficient.** Every tested extension admits an equal-delay assignment on the selected payments. It follows from alternating service and is only a consistency witness. Whenever two such extensions force an earlier interval separately, they must give that same witness value. Their agreement tests coverage. It cannot independently demonstrate that physical delivery times and waits transfer. Releasing the connection between purchases restores the earlier alternatives, including the [two different fourth stops](../STOP.md). One decisive comparison would record the middle phase **before** choosing any extra grants and compare it to the [three predicted fractions](../seven/THREE.md). That probe still needs an independent calibration.

This result leaves [flight versus handling](../flight/README.md), the conversion to proper time and gravitational effects open. An identified interval measures the separation of intake closes under the timing hypothesis. A return can carry several different payments.

## Reproduce the comparison

Run `python3 -IBS check.py` here with the standard library. It independently replays the [76 intervention panels](books.json.gz) and [eight follow-ups](returns.json.gz) and checks the [interval table](intervals.json.gz). Both priorities at 27 give the same conclusions. Run `python3 -IB acquire.py` and `python3 -IB wave.py` in the repository environment to repeat both native traversals. The thresholds and the larger single-buyer examples were selected after exploring the grant sizes. The three-return prediction preceded the intervention, and the two-intake prediction preceded the 207-reader test.

In the decompressed JSON, each purchase has a `gaps` table. Each row gives observer, first and last credit, duration in rounds under circuit transfer, then six flags. In order these indicate identification on the unextended book, with 12, 40 and 320 extra units at 233, with all two-way rounds transferred, and with one top-up using only the first two new closes. The `rounds` and `circuits` lists give an independent set of additional comparisons. Each circuit lists its closing directed contact and the signed coefficients on the directed contacts of the circuit.
