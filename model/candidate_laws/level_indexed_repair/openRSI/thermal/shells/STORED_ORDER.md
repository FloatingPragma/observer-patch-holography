# One job, the same door totals, three late answers

**2a and 2b · OW-26.** Observer 3251 can distinguish when a single unit was admitted at 4230 even when the amount, the final count at every outgoing door and the entire journal of a second observer at 6046 agree. Calling the unit a mass would require a separate [inertial comparison](BALLAST.md). This experiment establishes sensitivity to a stored job and its admission history.

[Forecast](STORED_ORDER_PLAN.md) · [Native runs](acquire_stored_order.py) · [Evidence](stored_order.json.bz2) · [Replay](stored_order.py)

## Read the last two replies

Keep the [pilot experiment](PILOT_REPORT.md) with a budget of 216. Choose which of three consecutive receipts at 3251 triggers the report. On each copy 3251 receives 48 payments and makes 51 issues after launch. Beyond its credit 60, look for two consecutive receipts from 3072 and 3434 in either order. Read the first credit of this pair. A dash means the pair is absent.

| One additional job at 4230 | Report on credit 18 | On 19 | On 20 |
|---|---:|---:|---:|
| Directly before launch | 64 | 64 | 64 |
| After local receipt 1 or 2, or issue 1 | 64 | 64 | 64 |
| After receipt 3 or 4, or issue 2 | — | 64 | 64 |
| After issue 3 | — | — | — |
| After the entire experiment clears | 61 | 61 | 61 |
| Control without the job | 61 | 61 | 61 |

The first and last purchase timings were predicted from the earlier records. The intermediate pattern was exploratory. Each setting repeats under priority reversal and both traversals. The pilot dates stay at **19, 24 and 55**. For each report choice the native replay compares the digest of 6046's full journal and the ten terminal page slots across the whole column. The [journal](../../../engine.py) gives the additional foreign credit field only to 0 and 5 on this preparation.

## What has been matched?

Compared with the control every purchase adds exactly the [same 22 outgoing payments](STORED_ORDER_PLAN.md) at 19 working stations. The replay subtracts the control's outgoing lists at each worker and follows the remaining doors in order from 4230 to collection. They never visit 3251. For the purchase after clearance they are a separate physical sequence of contacts. For an earlier purchase this subtraction is an accounting comparison. It does not identify a travelling object.

For fixed admitted amounts the cyclic lists explain why the final counts match. Consider another completed execution. Before any worker could issue more often than in that execution, all incoming totals are bounded by those of the completed execution, since each payer has used a prefix of its doors. At the proposed first excess issue the worker would therefore have at most its final holding in that execution, at most one. It cannot pay. Interchange the executions. This argument requires the same grants to have been admitted by the end. Whether each trigger fires is checked separately. It places no such bound on the **order** of incoming and outgoing entries.

**A hidden laboratory choice.** Granting just after 4230's third issue and granting on clearance both put the new unit after local posting seven. The native journal digests and retained pages at 4230 agree for those two timings. Observer 3251 has the same first 89 postings in each comparison, but the late pair separates them. A forecast based on the two journals, door totals and local funding versions alone cannot always recover the late reading. The laboratory had different admission instructions. Clearance is an externally supplied condition.

Giving the job before launch or on 4230's first new receipt gives identical signed books everywhere after launch. Initially the empty seat can take one unit without paying. On the first receipt both preparations have the same spendable stock before the next issue. No earlier detector sees an extra payment from that seat.

The detector is active and the extra job participates in the exchange. Neither a fall measurement nor a light deflection follows from the shift. A source test for gravity must still establish an independent inertia, a calibrated range change of a freely released body and a scale for the predicted attraction. Run `python3 -IBS stored_order.py` and, with native dependencies, `python3 -IB acquire_stored_order.py`.
