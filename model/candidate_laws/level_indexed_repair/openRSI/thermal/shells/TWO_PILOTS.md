# Which receipt did the clock date?

**2a and 2b · OW-03 and OW-27.** On two trials 6100 gets the same complete sequence of signed entries and the same incoming fields through pilot tick 18. At tick 16 it receives a payment descended from the selected stop at 6118 in both trials. The observer at 6118 gets opposite answers from 6369. This holds when the pilot starts on the first available unit at 5873. A different launch rule can miss the date by one tick even when every worker has the same prior records.

[Two pilot plan](TWO_PILOTS_PLAN.md) · [Joint plan](JOINT_REPORT_PLAN.md) · [Launch plan after the miss](LAUNCH_PLAN.md) · [Acquisition](acquire_two_pilots.py) · [Independent payment replay](two_pilots.py)

## The readings

Use the [two releases after clearing 5626](PAYER_TRANSFER.md) on the joint opening 1477, with two extra units at the first new receipt at 6369. A starts at 5873 and B at 6114. Number the receipts at 6118 from 1, credit 70. Use a separate copy for each stop. Each receiver retains a group of incoming payments followed by at least one issue. Each group in its window includes exactly one payment from the specified donor. Count those payments as ticks. Mark the first tick with a payment from the final relay where the donor-only control lacks one. All tick labels belong to that receiver.

A new mark could have come from earlier traffic. To check it, match each receipt to the issue of the same ordinal on the same directed contact. In the new part of each journal assign each posting at 6118 its local position. At every other posting retain the greatest such position in its past, initially zero. Take the maximum of the previous local value and, for a receipt, the sender's value on the matched issue. This recurrence follows by induction over the payments. Test the value on **the particular incoming payment**, before combining it with the rest of the receiver's past. This ancestry concerns the payment journals. It does not assert that the receiver knows the route or can decode what happened there.

## Two clocks for identical inputs

The [first archive](two_pilots.json.gz) uses separate routes and clearances. The third payment into 6118 is from 6369. Through this payment every incoming field at 6118 agrees on A and B and with the copies without a pilot. Grant two extra units at the selected receipt and fund the relays as specified in the plan.

| Receiver and donor | A1 | A2 | A3 | A4 | B1 | B2 | B3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 6126 on 6377 | 4 | 7 | 8 | 10 | 4 | 9 | 10 |
| 6134 on 6385 | 6 | 9 | 10 | 12 | 6 | 11 | 12 |

Every first new mark descends from the selected receipt. Each third date repeats with **zero** extra units at 6118 and only downstream funding, using its ordinary payment to 5877. Withhold that funding too and no new mark appears through ticks 10 and 12 respectively. The 192 native trials include both priorities, both traversals and donor budgets 72 and 108. The preparations and addresses were chosen with the short payment rule before native acquisition.

Subtracting the two first dates gives a translation by two that predicts all the other dates on this menu. At either clock the fraction of the first two gaps taken by the first is $3/4$ on A and $5/6$ on B. This is the predicted comparison from the balanced contacts. A positive change of unit and origin preserves those fractions. They are directly measured fractions **of report gaps**. Transferring them to the source requires stable report delays. A delay that depends on prior traffic is still possible.

## A mark and a reply in one trial

The [joint archive](joint_report.json.gz) uses one extra unit at 6118 and routes the report through 5873. Ask whether 6369 returns before the next issue after the two departures. The four answers are **no, yes, no, yes**. Each repeats without the relay grants beyond 5873, then with no new mark inside the window. There are 144 native trials.

| Receiver | A3 | A4 | B3 | B4 |
|---|---:|---:|---:|---:|
| 6108 first new payment | 10 | 12 | 12 | 13 |
| 6108 first payment descended from the stop | 10 | 12 | 12 | 14 |
| 6100 first new payment | 14 | 16 | **17** | 18 |
| 6100 first payment descended from the stop | 14 | 16 | **17** | 19 |

The shorter clock dates A4 and B3 to 12. Its signed entries agree through clearance and its incoming fields agree through all 14 pilot ticks between those copies at fixed priority and budget. The longer clock missed the forecast of 16 for B3. On B4 the two early payments have no new posting at 6118 in their past. Tick 19 at 6100 is a retrospective reading of the signed entries beyond the 18-tick window. The donor-only copy also receives from 5857 then. The longer B4 trial has **no verified new mark dating the stop inside the window**.

Even at a correct date the relay carries an earlier fact than the answer. Its last ancestor at 6118 is posting 7 on A3 and B3, or 8 on A4 and B4. These are departures after the chosen receipt, which occurs at position 5 or 7. The return is determined by the subsequent intake and closing issue. A measurement that uses the mark itself as the value of the answer would conflate those two experiments.

## A missing bit at launch

Use the [launch archive](launch.json.gz). After the 6100 preparation through clearance 5383, clear one extra unit at 6398 and then one at 6179 or reverse their order. Each pays straight to collection. Neither participates in any of the original exposures. The native check compares every worker tape, grant cut and stored register, including the foreign stamps, in the two preparations. All agree. The lab knows the order. Collection adds two to its count. The [service](../../../service.c) also carries the alternating side into the next launch.

**Necessity.** On fresh copies grant 5873 and 6118 one unit each together. Each points straight to the other. If 6179 cleared last, 6118 first issues to 5873. If 6398 cleared last, 6118 first receives from 5873. These are different first signed events under either priority. Thus even pooling the complete prior worker records cannot give a single answer for this grant instruction when the lab's order is omitted. Two distinguishable preparations suffice to require one binary distinction for exact prediction.

**Sufficiency on this service.** At clearance the two blank visits leave the next side opposite the last issuing side. From identical working data, grants, priorities and that one bit, induction using the [service rule](../../../RULE.md) fixes every future posting under the same deterministic record-triggered program. The absolute visit count drops out. The bit is needed in the worst case for this class of launches, not for every experiment. It can be established by specifying which of the two direct clearances ended the preparation. A diagnostic visit is never used as elapsed time.

**How to make the bit irrelevant.** From rest grant only workers on one side. Until the first actual issue allow no additional intervention depending on an empty visit. Either this side acts first or the other side has a single empty visit. Both cases then give identical worker events, outgoing payloads and next side. A program keyed solely to the corresponding observed events thereafter gives the same continuation by induction. This argument concerns the alternating native service and does not require a new repair rule.

On A grant the pilot at 6351 together with 5873, both odd. On B first grant 6114 alone. As soon as 5873 receives from it, admit the pilot before the next issue. The lab supplies this coordination. Without this gate a simultaneous grant to 6114 and 6351 straddles the two sides.

| Last clearance | Pilot release on B | First new dates A3, A4, B3, B4 | Which of them descend from the selected stop? |
|---|---|---|---|
| 6179 | together | 14, 16, 16, 18 | all |
| 6398 | together | 14, 16, 17, 18 | first three |
| either | at receipt | 14, 16, 16, 18 | all |

Each order has one crossing trial and 26 pilot trials per priority and traversal, 216 native runs altogether. Unchanged A and donor-only trials are reused. The gate restores the same signed suffixes at every worker, grant cuts and sampled input fields under both orders. At the common tick 16 the full signed sequence at 6100 through clearance and every incoming field through tick 18 agree between A4 and B3. The tested budget, priority and traversal changes preserve the comparison.

**What can another observer predict?** Even after learning the first payer and the first three incoming packets at 6118, 6100 cannot use its own matching readings to give the reply with certainty. Under a balanced choice of A4 and B3 any prediction from those readings alone has error one half. A single additional bit distinguishing third from fourth receipt suffices on this pair. In fact the two departures on the third receipt miss the door to 6369, while those on the fourth include it. The experiment distinguishes a report date from an issue count. It supplies neither a spontaneous quantum probability nor a gravitational rate shift. A local realization of the coordinated grants and a second clock comparison with independently constrained propagation delays would distinguish further accounts.

Run **python3 -IBS two_pilots.py** here. It reconstructs the signed trial words and ancestry from the starting doors, grants and alternating service, and compares the recorded fields. With model dependencies run **python3 -IB acquire_two_pilots.py**, then repeat with **--joint** and **--launch** to check the full archives, including populated fields and traversal agreement.
