# C can predict D’s answer in four offers

**2a · OW-03/30 · 2 January 2027.** A joint test distinguishes [two prepared lists](../RESULT.md) that give the same probabilities on each side separately. Here C learns **both** isolated bits on one copy. D’s positive result never repeats immediately. Three new offers on the left recover which result D gave, provided the observers know which test D ran.

[Local forecast](PLAN.md) · [Follow-up forecast](FOLLOW.md) · [Reader](repeat.py) · [Native offers](repeat.json.gz) · [Native follow-up](follow.json.gz)

## What a single observer can read

Use [level-indexed repair v0.1](../../../../../../../../../../SPEC.md) on the first bounded Level 202 placement, in ordinary order. Stop at the end of U’s intake containing its specified receipt from P. Hold unrequested service and make no grants. A letter offers one ordinary payment to its station. Use the [same station names, openings and stops](../RESULT.md). The laboratory supplies the stop, copies and order. An offer number counts requests, with no claim about elapsed time.

On one copy offer **DDXC**. C reads only its first new payer and first new payee. On another copy offer **DDCXDCD**, called J. D reports its last recipient or refusal. The following rule works on all twelve selected trials and all 2,184 wider trials.

| C’s first payer | C’s first payee | D’s answer on J | Selected | Wider |
|---|---|---|---:|---:|
| X | D | C | 3 | 499 |
| D | X | Y | 3 | 482 |
| D | D | refusal | 3 | 50 |
| X | X | refusal | 3 | 541 |
| D | U | refusal | 0 | 607 |
| absent | absent | refusal | 0 | 5 |

On the twelve selected trials the left bit is one when C pays D first. The right bit is one when D pays C first among C’s payers. Across each opening the four pairs occur once each. Both contacts also occur in J before its last offer. On the wider panel C sometimes pays U, so the table retains that case. The reader checked every shorter fixed word among U, C, D and X. For each of the 84 words of lengths one through three, some identical sequence of new signed contacts at C occurs with both payment and refusal on J. This lower bound excludes earlier entries, offer numbers and separate reports of failed attempts.

The selected trials use openings 54, 71 and 84. The wider panel uses [opening 54 at P5 through P10](../README.md) with three, six or nine extra grants and the original controls. Four trials overlap. These are counts on fixed panels. The forecast used the earlier signed books, including those on 71 and 84.

There is a conditional limit on a quantum description of the **four individual preparations**. Give them equal weight. Suppose all preparation information available to the fixed DDXC test passes through a single system of dimension $d$, with no side information. For density matrices $\rho_i$ and the four effects $E_i$ for guessing the preparation, the mean success is bounded by

$$
\frac14\sum_i \operatorname{tr}(\rho_i E_i)
\leq \frac14\sum_i \operatorname{tr}(E_i) = \frac d4 .
$$

Here $\rho_i \leq I$ and the effects sum to the identity. Perfect identification therefore needs $d\geq4$ in that description. The bound concerns the whole input to this test. It places no such requirement on a description of just the two list averages.

## A repeat and a change of order

Run **JJ** on one copy. Every first J agrees with a fresh copy down to the tickets. The last offer of the second J always fails, including after all 981 wider positives and all six selected positives. This fails immediate repeatability on the same apparatus. The [Lüders repeatability theorem](../../../../../../../../../../../../../Lean/EventAlgebra/LuedersPhaseInstrument.lean#L495) requires the answer to be certain again. A different implementation or a destructive reading remains possible. The [same effect table can admit different updates](../../../../../../../../../../../../../Lean/EventAlgebra/LuedersPhaseInstrument.lean#L795).

Swap offers five and six to get **DDCXCDD**. The last offer always fails. On every positive J, the **same payment** comes at offer six in the control. Even the sequence of successful tickets is identical on those positives. On every trial, including refusals, the two schedules leave **identical additions to every station’s book** and the same collection of successful tickets.

This gives a limit on what later observers can infer. Each station started with the same holdings and door in these two runs. The matching credits and debits leave the same amount available and the same next door. Any next offer therefore gives the same answer and preserves the match. Induction covers all later sequences of such offers, including choices based on replies. Even the combined future payment records cannot reveal which schedule ran. The distinction at offer seven needs the request record. This observation about the control was made after examining the results.

## What remains on the spent copy

After J give **U, C and X** one offer each on that same copy. The observers compare just the three new replies. C must pay U and X must pay 65155. If so, U paying S identifies D’s earlier payment to C, and U paying C identifies D’s payment to Y. All other replies predict refusal. The three offers are confined to the original left side after the two sides interact during J.

The follow-up was selected by calculation. The native test covered the twelve selected stops and the first occurrence of each of 22 combinations of available amounts and next doors at U, C, D and X in the wider panel. All 34 agree. For a word confined to these four, those data determine each recipient and refusal. A payment updates the sender and credits an internal recipient. External recipients never send back. Induction carries the check to all 2,184 wider cuts. The calculation also gives three controls.

* Offer UCX **before** J. C never pays U.
* After J keep only the UC criterion that C pays U. There are 21 false positives. In all 21, X would pay H instead of 65155.
* After J even an adaptive pair of offers among the four stations cannot always separate success from refusal. For first offers U, C, D and X respectively, consider replies C, refusal, refusal and 65155. For each such first reply, every choice of second offer leaves a pair with the same two replies and different answers on J. The reader checks these collisions using the 22 representatives.

The suffix recovers the answer to **J** even on the swapped copy. It cannot certify that the seventh offer actually paid without the schedule. The evidence supports a classical account with two jointly readable bits on the selected preparations. It leaves quantum phase, freely repeated measurement and a restored instrument open.

Run `python3 -IBS repeat.py` to check the archives, original stops, signed contacts, ordinals and bounds. In the native environment `python3 -IB repeat.py --renew` and `python3 -IB repeat.py --renew-follow` regenerate and compare the two uncompressed archives without replacing them.
