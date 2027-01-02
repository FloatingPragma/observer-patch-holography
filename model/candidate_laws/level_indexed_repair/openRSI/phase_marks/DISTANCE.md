# Can 40 read the balance at 10 without seeing a single payment at 10?

**2a and 2b · Bounded Level 202, opening 1486 · OW-26/27 calibration.** Yes, given the preparation and a marked stop. **Count receipts at 40, with five successive one-unit grants at 23.** The counts distinguish all 101 possible funding deficits. On the two service priorities this gives the same balance as [the two neighbours](BALANCE_METER.md) at all 2,385 allowed combinations of stop and balance per priority. The instruments use different continuations of matched preparations.

[Proof and decoder](leaf_distance.py) · [Native trials](acquire_distance.py) · [Receipt counts](count_replies.json.gz) · [Sixth probe](presence_replies.json.gz)

## One observer and one counter

Use the [104 contrast](ENCLOSED.md) funded at 10, starting after initial clearance. Reset 40's receipt counter there. The laboratory promises 103 units at 10. On a copy at a certified end of service just after 10 pays collector 42, keep any outstanding d units out. Let all payments finish. Record 40's count C since the reset. Grant 23 one unit and clear. Repeat to obtain five separate increases in 40's count. The six numbers are the entire input to the decoder. A clearance signal is supplied. A zero cannot be certified by a short wait.

For example, C = 21 followed by **0, 1, 0, 1, 1** gives d = 4. Change only the last answer to zero and d = 5. At 10's first collector posting the two balances are 97 and 96. At a later posting j take the balance $1+m_j$ in the fully funded reference book and subtract d. The cut label and reference balance enter only this conversion. Counting at 40 measures total admissions. It cannot locate earlier admissions inside that total. In particular d = 0 gives the same six answers at all 48 stops, where the balances need not agree.

**An instrument control.** If 40 keeps only whether a receipt occurred after each grant, the five bits and C separate exactly 100 classes. At d = 82 and 83 both give C = 5 and 01001. The last nonzero count is two versus one. A sixth grant at 23 gives **zero versus one**, recovering all 101 using presence alone after C. Both replies were taken on fresh continuations.

## Why the comparison works at every stop

After initial clearance the eight next doors have [number](DOORS.md#predicting-the-eight-answers-from-the-source-distribution) $(640,1)$ in $\mathbb Z_{1040}\times\mathbb Z_2$. Paying the admitted units through to clearance adds $(103-d)(483,1)$, regardless of the cut. The earlier proof by payment conservation and complete turns fixes all eight next doors. The number of issues at 40 equals its receipts because it starts and ends with one unit and received no external grant. Issue totals are independent of legal order. Thus distributing the same total over earlier services does not change C or the future probe counts.

For each d from 0 through 100 the reader clears the $103-d$ units by serial payments, then clears five successive grants at 23. It checks the resulting door numbers independently by addition. The six-count tuples are distinct. The table is built before the trial records are opened. There are 22 values of C, with 20 leaving a choice.

**What was run.** For each priority and each direction of worker traversal, the native trials use the first collector cut at entry 3 of 10, the one cut admitting all 101 deficits. They reproduce all five increases for each d. The two difficult cases were repeated with six grants. For the remaining cuts the reader uses the [existing stopped copies](all_balances.json.gz), verifying C and the eight resulting door reports separately on each. Equal reports give equal replies to the new grants by the same clearing rule. This step extends the measurement by proof. The comparison with the relay meter uses its own counts and one different continuation at 10.

**Minimum costs.** Each action admits one unit to one worker and waits for clearance. A fixed sequence is chosen before seeing C. Feedback may use C and all earlier answers.

| Report after C | Allowed recipients | Fixed | Feedback |
|---|---|---:|---:|
| Receipt count | All eight | 5 | 4 |
| Receipt count | All except 10 | 5 | 5 |
| Receipt present | All eight | 6 | 4 |
| Receipt present | All except 10 | 6 | 6 |

Partition the 101 choices by C. For an action, advance the doors of each remaining choice by serial payment. Subtract a direct grant to 40 from its issue total to get its receipt count. Partition again by this answer or its presence. For a fixed program the same action must work across the whole partition. With feedback a different action is allowed in each part. A singleton succeeds immediately. With no actions left a larger part fails. Otherwise an action succeeds precisely when every resulting part succeeds with one less action. This exhaustive recursion excludes every shorter fixed program. With feedback three counts still fail in five initial classes. Four suffice in all, unless 10 is excluded, when one class still fails. If only presence is kept those two failure counts are eight after three probes and one after five probes outside 10. The optimal four with feedback is a finite prediction. Only the fixed grants at 23 were needed for the direct count measurement.

## A different comparison with the early record withheld

The [relay experiment](BALANCE_METER.md) leaves 338 pairs per priority identical in the seven payment books outside 10 through the first clearance after stopping. They reduce to fifteen pairs of deficits $(d,d-1)$, all available at entry 3, with
$$
 d\in\{6,19,22,26,30,34,45,50,62,65,73,77,88,92,97\}.
$$
Conceal both the pair and its member. Ask only for **lower or higher balance within the pair**. Start fresh counters at clearance, withholding C and all preceding records. At each probe 19 and 40 report [issues through outlet 0 less issues through outlet 1](../thermal/IMBALANCE.md). Both outlets lead to the collector. A signed reading requires distinguishing the outlets. Either send the ordered pair or retain only its sum or difference.

| Probe sites | Reading | Fixed | Feedback |
|---|---|---:|---:|
| 3, 10, 21, 38 | Pair | 7 | 7 |
| 3, 10, 21, 38 | Sum or difference | 9 | 8 |
| All eight | Any of the three | 6 | 4 |

For each detector write F = 1 when its next outlet is 1 and zero otherwise. Each signed count is the change in F. The cumulative pair therefore follows by translating the two initial door reports by the grants so far. Summation over time is invertible given successive reports. Start with $15^2$ possible lower versus higher confusions. For a fixed program delete a confusion as soon as a report differs. For feedback use the preceding recursion, stopping when a part has only one class. The reader checks both lower bounds and the corresponding constructions.

**Direct checks.** [Seven grants at 10 and the sequence 19, 10, 3, 40, 10, 3](distance_replies.json.gz) work for the pair. The latter also works for each scalar. The [feedback trial](feedback_replies.json.gz) starts at 40, then funds 40 for sum −1 or 19 for 0 or +1. The full rule in `POLICY` uses only previous cumulative sums. Seven cases finish after three probes, the other 23 after four. Neither observer alone can decode this program even with the applied actions and its entire new payment book. At 19 compare d = 22 and 21. At 40 compare 6 and 5. With the early count kept, its residue modulo eight and just the first four presence bits at 23's probes distinguish all thirty deficits.

## What this settles for gravity

Observer 40 can check the source funding on stopped copies using the same receipt counter that [brackets the seven exchanges](FALL.md) on the uninterrupted arm. The new grants disturb the continuation. Do not append their replies to the original seven exchanges. The calibration identifies the funding variable and tests the balance conversion using an independent measurement. It does not price a unit, turn receipts into durations, certify coherence or imply gravitational coupling. A classical service account reproduces every answer. Once different histories have reached identical working data, the [last-unit comparison](LAST_UNIT.md) illustrates why later probes cannot recover their earlier order.

Run `python3 -IBS leaf_distance.py` here. With the reference dependencies installed run `python3 -IB acquire_distance.py` for the native trials. The records are separate for each priority. Each traversal must reproduce the same bytes.
