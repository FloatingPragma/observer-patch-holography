# How 4720 can ask two different questions

**2a and 2b · OW-26 and OW-27.** On fresh copies of the same preparation, observer B = 4720 can read **both** the [two relays' combined answer](RELAY_PAIR.md) and, on the matched subset, the [order of payments at A and B](NESTED_GAPS.md). Each question takes one local intervention. The answers can vary independently even when the complete unperturbed inputs of both receivers agree.

[Native purchases](acquire_paid_return.py) · [Signed books](paid_return.json.gz) · [Independent replay](paid_return.py) · [Single-unit lower bound](trigger_cuts.py)

## Which cases count

Use bounded Level 202, opening 1477, placement zero, stock one. Clear 8,192 each at 732 and 2124 together. A = 5170 has credit 215, B has 329. Release one unit at a worker other than A or B on a fresh copy. Keep the 43 choices on which B reaches credit 335 without intervention. For the order question keep the 28 of these with the specified six payers at each station. Qualify on the untouched copy. On another copy of that same release put a reserve at B and let B act on its own book. Eligibility and matching the copies are laboratory inputs. No participant needs the launch label to choose the trigger or read the answer once this panel is prepared.

## First question, using the fourth payer

1. Remember who pays B at credit 330.
2. Immediately after credit 331, before the next issue, admit one extra unit at B if that first payer was 4509 and two if it was 4505.
3. Read the payer at credit 333. Answer **yes exactly for 4505**.

| First payer | Extra units | Fourth payer 4505 | Fourth payer 4509 | Fourth payer 4941 |
|---|---:|---:|---:|---:|
| 4509 | 1 | 15 | 16 | 10 |
| 4505 | 2 | 1 | 0 | 1 |

Reversing intake priority moves one no from 4941 to 4509. Reversing traversal changes nothing. Each answer uses an actual posting. In **16** cases at least one of 3502 and 4937 gives a positive report on the untouched copy. In **27** both give negative reports. B's answer agrees in all 43 cases.

On the untouched copy let P span credits 332 to 333 at B and Q span 333 to 335. If the [same radial shape up to fixed gain](RELATIVE_GAIN.md) fits all 520 order comparisons, the [relay inequalities](RELAY_PAIR.md) give a further prediction for that copy. Yes forces $Q/P<4/3$. No forces $Q/P\ge37/27$. The grant tests an association between reproducible readings. It supplies no evidence that elapsed time obeys that weighting.

## Second question, using the fifth payer

On a separate copy of any of the 28, wait until credit 333. Admit one extra unit there and read the payer at 334. **4941 identifies X** on all five X releases. **4505 identifies Y** on all 23 Y releases. Here X means the untouched receipts of A and B occur in the order ABBBAAABBBAA, and Y means BBAAABBBAAAB. The payment chain establishes these orders without assigning durations.

| Original release | Fourth payer on the first test | Relay answer | Fifth payer on the second test | Original order |
|---|---:|---|---:|---|
| 3142 | 4505 | Yes | 4505 | Y |
| 3323 | 4509 | No | 4505 | Y |
| 6114 | 4505 | Yes | 4941 | X |
| 5873 | 4509 | No | 4941 | X |

On these four the [original input histories](relay_pair.json.gz) at both A and B agree byte for byte, including the contents delivered before any discard. Knowing one answer cannot give the other.

## The return carries the distinction

After the credit 333 trigger, the same two issues occur on all 28. The first nine new signed postings at B agree. The **next receipt** can distinguish the two orders. On 3142 and 5873 in the earlier test even the first seven postings agree, through the third receipt and its following issue. The eighth posting separates them. The issuing door follows from the initial hand and local issue count. It cannot reveal the distant difference at the trigger.

There is an earlier clue if B can inspect discarded inputs. At the very first receipt the arriving pair of reporter marks is (2192, 1874) on four Y releases and (2187, 1868) on another five Y releases. The remaining 19 read (2196, 1876), with five X and fourteen Y. On these 19 the two receivers' complete inputs agree through clearance on untouched copies. The mark cannot classify the whole panel.

The extra unit changes the path. In the second test B serves two units together where it would have served one. On 5873 the next two payers change from 4505 then 4941 to 4941 then 4505. Moving the same funding among the tested cuts preserves every worker's total count by incoming door and its entire sequence of outgoing doors on each release. This preserves each directed contact and its ordinal at issue. Its place among the receiver's other postings can change. Waiting until credit 334, 335 or full clearance to admit the one unit leaves 3142 and 5873 indistinguishable through the shorter book at B. Admitting it at 332 fails on 3142 and 3323. These controls separate the order of the postings from the totals. Service rounds in a replay are never used as elapsed time.

## Moving the grant by one local issue

Keep both protocols intact except for the funding position. Wait for B to issue once immediately after the trigger credit, then admit the same extra amount before its next receipt. The [native control](issue_delay.py) checks that this cut exists on all 43 and all 28 respectively. The trigger receipt and next issue are unchanged. All workers still retain the same counts by door and sequence of issues through clearance.

* **First question.** Seven signed B histories change. In ordinary priority the fourth payer changes on 4716 and 4947. The original yes rule fails on 4716, where 4941 replaces 4505. On reversed priority the fourth payer changes on 4298 and 4513. Both still give no. Thus moving one local purchase can matter even to a test that reads only a subsequent payer.
* **Second question.** Only the signed B history on 4501 changes. All 28 fifth payers keep their identity under both priorities.

A single amended test reads the relay answer correctly at either funding position on all 43. Answer yes if the fourth payer is 4505 **or** if the first was 4505 and new postings seven and eight are both receipts. On 4716 with delayed funding the two receipts now come together. On 4505 an issue still separates them. This uses no information after credit 333. The [independent replay](paid_return.py) verifies the rule under both priorities. This amendment was selected after inspecting the control.

## Exactly two units in the worst case

Give B its signed postings alone. Permit the extra funding at launch or immediately after a local posting. Require a verdict on a finite observed prefix without a clock, silence, an end signal or information from another worker. One unit cannot guarantee the first answer on the 43.

On **4716** and **4505** the answers differ and the original twelve postings agree. Any rule using one unit must choose the same cut on both, or never spend. The [native check](trigger_cuts.py) tries simultaneous funding and each of the twelve cuts. At every cut the 13 postings on 4716 are exactly the first 13 of the 19 postings on 4505. Thus any decision made on 4716 must also be made on 4505. The same argument applies to a zero-error randomized rule by fixing its coins. The first test attains the worst-case bound.

A stronger detector can save one unit. Inspect the first arriving reporter mark for 0 **before discard** on the branch with first payer 4505. It reads 2192 on 4716 and 2187 on 4505. Use yes for 2192. On the other branch keep the one-unit test. The initial delivery precedes the intervention. Access to that mark is an additional assumption.

## Replay

Run **python3 -IBS relay_pair.py** and **python3 -IBS paid_return.py**. The second reader checks 223 funded histories per priority. It starts each worker at the paid door after the joint clearance, serves its current surplus through successive doors, orders simultaneous receipts by the specified priority and adds the extra grant at the recorded cut. It verifies every signed direction and mask through clearance. Launch and late funding are recorded separately from payments.

In the model environment run **python3 -IB acquire_relay_pair.py**, **python3 -IB acquire_paid_return.py**, **python3 -IB trigger_cuts.py** and **python3 -IB issue_delay.py**. Both traversals and both intake priorities are tested. The 892 funded histories in the main replay include controls and repeated directions of traversal. They are deterministic checks of the same 43 releases. The protocols were developed on this panel. No extrapolation to another preparation, gravitational response or autonomous clock is assumed.
