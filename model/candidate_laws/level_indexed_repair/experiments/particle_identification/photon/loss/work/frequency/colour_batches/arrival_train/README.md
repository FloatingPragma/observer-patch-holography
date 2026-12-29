# Faster and slower native arrivals buy the same work

**Three equally spaced payments bought three jobs at station 3432 at either measured arrival rate.** The rate was read at the inlet, before capture, from its own upstream receipts. Both rates occurred on each of the two inlets of the previously measured flight. The entire seed-1480 stock-four settlement ran from its ordinary opening to clearance without guides or additional grants. [Original eighteen-contact passage](../../../../../../propagation/ordinary_front/single_issue/unprepared/README.md) · [Paid books](books.json.gz)

### 2a, 2b · Which clock and which payments?

Before each issue to 3432, payer 3249 counts receipts from its other two neighbours, 3070 and 3428. Payer 3251 counts its receipts from 3072 and 3434. The receiver contributes no ticks to these counters. Each tick and each detected payment have two matching local entries. Consider every three consecutive emissions on each inlet, then take the first train with two equal gaps of two upstream receipts and the first with two gaps of three. The selection uses only the inlet dates.

| Inlet | Upstream clock at the three emissions | 3432 credits at the corresponding captures | Work from the three pulses |
|---|---|---|---:|
| 3249 | 2, 4, 6 | 1, 4, 7 | 3 jobs |
| 3249 | 562, 565, 568 | 824, 827, 830 | 3 jobs |
| 3251 | 2, 4, 6 | 2, 5, 8 | 3 jobs |
| 3251 | 530, 533, 536 | 778, 781, 785 | 3 jobs |

The original settlement made 469 payments from 3249 and 480 from 3251 into this receiver. All 945 overlapping three-pulse windows are in the comparison. After one gap of two ticks, predicting the same next gap succeeds in 332 of 384 cases on 3249 and 343 of 394 on 3251. After a gap of three, it succeeds in only 1 of 40 and 2 of 45 cases. The slow triples are brief episodes in an irregular train. These ticks are real incoming payments that help fund the emitter. Their relation to a uniform physical time or to the phase of a travelling field remains open.

### What was bought on the same arrivals?

For each of the twelve listed pulses, replay every actual earlier receipt at 3432 through the selected gate. On independent copies hold the final payment, or let it arrive, then buy every job 3432 can pay until its next refusal. On the 3249 cases that one deposit changes the bid from zero jobs to one. On the 3251 cases it changes the bid from one job to two. The full receiver prefix and both ends of the selected transfer match the uninterrupted settlement. A thirteenth assay on credit 1380, the actual last payment of the known eighteen-contact passage, also changes zero to one. [Earlier two-inlet and local standards](../README.md)

The work can also be accounted for on each uninterrupted train. Count 3432's actual outgoing jobs, add its affordable jobs after the last receipt, subtract those available before the first, and subtract deposits from other inlets. For the last row these readings give \(7+2-1-5=3\). The same accounting gives three on each other row.

If one identifies work per pulse with \(k f\), using one common scale and measuring \(f\) as pulses per upstream receipt, the rates are \(1/2\) and \(1/3\). The best possible scale is \(k=12/5\), still missing one job per pulse by **one fifth of a job** in each direction. Counting all payer credits instead gives rates \(1/3\) and \(1/4\) on these same trains and a minimum discrepancy of one seventh of a job. This excludes those readings of pulse repetition rate as optical colour for the measured work. An individual pulse could still have an independently measured optical frequency and deposited energy. [Mounted field frequency and energy comparison](../blind_tag/centroid/README.md)

Run `python3 -IBS read.py` to check the clocks, all window outcomes and both work measurements. Run `python -IB acquire.py` in the reference-law environment to reacquire them. [Acquisition](acquire.py) · [Reader](read.py)
