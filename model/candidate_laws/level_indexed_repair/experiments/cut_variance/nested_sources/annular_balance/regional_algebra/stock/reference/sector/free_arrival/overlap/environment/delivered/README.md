# Observer 2 receives 55’s answer

**2a and 2b · Bounded Level 202 opening 1522.** Observer 55 checks whether its first payment after warm enrollment came from 74. Observer 2 reads 55’s answer and compares it with its own first payer. The ten yes reports split evenly between payers 1 and 9 at 2 on the equally weighted [640 original trials](../README.md).

Reserve two clear payload bits before the warm settlement. After the source adjustment and the independent exterior payment have both cleared, 55 sets one bit for yes or the other for no. A blank at 55 at that cut counts as no. The laboratory supplies these cuts, the bit setter, the code and **three** single admissions, first at 55 and then twice at 32, each after ordinary clearance. The sequence was chosen retrospectively. Nobody prescribes the payment route.

Starting at its own warm mark, 2 records the first payer and stops at its first incoming payment bearing either report label. It needs no sender timestamp, stage labels or timeout. The closing payment arrives between receipts 1 and 7 on all 640 trials. For all ten yes cases the first payer has already been recorded before the report arrives. On 96 no trials, 2 had no incoming payment before the laboratory cut. The report alone does not let 2 identify those blanks. The report arrives on admissions 1, 2 and 3 in 298, 226 and 116 cases respectively. These admission indices are laboratory checks.

| Source | Outside payer | First payer at 2 | Report at 2 | Receipt number after warm |
|---|---:|---:|---|---:|
| 2/0 | 105 | 1 | Yes | 2 |
| 2/0 | 113 | 1 | No | 2 |
| 3/0 | 105 | 9 | Yes | 3 |
| 3/0 | 113 | 9 | No | 3 |

On each row, swapping the two codes and reversing service order preserves the decoded reading. Silencing the sender eliminates the marked report. Ignoring the two report bits, all follow-up payments match across the controls. At fixed source, the two outside choices even give 2 identical complete post-warm books with the two bits removed. The timing and contacts at 2 alone miss the distinction on those trials.

If the diagonal entries in the table have weight $(1+t)/640$ and the other two $(1-t)/640$, leaving the remaining weights unchanged, the conditional share whose first payer was 1 among 2’s yes receipts is $(5+t)/10$. The two original observations can therefore be compared at a single receiver. The [calibration of the joint entropy](../pair/README.md) uses the earlier books, before the reports. The weighting of the trials, the apparatus and the cost of shipment are explicit inputs. No conversion to proper time or physical stress follows from delivery.

Run `python3 -IBS read.py` for a replay from earlier issues and the [paid reports](reports.json.gz). In the model environment run `python3 -IB acquire.py` to repeat the native trials. It also checks the two original adjustments against the archive, including all unreserved payload bits.
