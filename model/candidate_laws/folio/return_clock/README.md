# What does a Folio clock count on a return?

**A sender can gain a tick on a direct return solely because its next payment has higher priority.** The reply can have exactly the same four answers in both runs. This limits how we can use that clock for [ranging](../GEOMETRY.md#four-directions). The final OPH law remains open.

[Plan](PLAN.md) · [Reader](audit.py) · [Results and hashes](receipts.json)

## 1 · What survives settlement?

On the complete level 0 sphere, put one unit at 0:6 with a deficit at 0:10. Of 256 [starts](../openwave/RELEASE.md), 154 have a return to the launching account. Of 396 returns, 51 take two payments and 297 take at least ten. The longest takes 1,068. Every return follows dispatch at the next local version. **The sender has no attempt on which its fourth answer could advance.** In 132 cases the whole home has no intervening attempt, including a trip of 62 payments.

This follows for any returning single unit. Until it comes back, only its current holder can try to pay. Repeated refusals there cannot advance the exhausted sender. Payment counts describe these trips without assigning a duration to a payment.

## 2a · What changes with two units?

Give 0:6 two units and 0:10 a deficit of two. Use 256 new streams with both address priorities. For the [specified direct returns](PLAN.md#2a--observer-measurements-and-effective-fields), A pays an empty B. B replies on its next visit. That reply is A's next receipt. Both accounts have ordinary priority. Count all attempts strictly between the two entries on A's version line.

| Reading | Lower address first | Higher address first |
|---|---:|---:|
| Qualifying replies | 10,524 | 10,551 |
| A still funded | 30 | 37 |
| A still funded and ahead of B | 21 | 0 |
| A gains at least one fourth-answer tick | 21 | 0 |
| B refuses at least once before paying | 570 | 575 |
| Violations of the payment prediction | 0 | 0 |

**Why the prediction holds.** At dispatch let A retain q units. B now has one unit. The [law](../candidate.py) orders ordinary accounts by address. A refusal leaves that order unchanged. If B ranks first between the two, A cannot take a turn before the reply. Otherwise B cannot take a turn until A is empty. Since A receives nothing in between, it must make exactly q payments in that case. Every payment advances the fourth answer. Some refusals can advance it too. Intervening visits elsewhere leave this argument intact.

In particular, after a previous payment B has a positive chance to refuse once more before the same success. On the allowed histories the extra refusal changes its report while leaving A's intervening word unchanged. The local word alone cannot resolve B's processing delay.

## 2b · What can observers 0 and 19 agree on?

Both receive the same complete pages at settlement. Match by both addresses and both outgoing payment numbers, counted from zero. There are 10,343 common replies with identical sequences of four-answer masks at B. In 21 the number of sender ticks differs. In 19 of those the balance left at dispatch also agrees.

For example, on stream 202612230018 the first payment from 0:6 goes to 4:5 and leaves one unit. The first payment from 4:5 sends it a reply on four yeses. Between those entries 0:6 records one payment with the lower address first and no attempt with the higher address first. The comparison uses two separate releases. The addresses and service words agree. No independent clock establishes that the two durations agree.

These are exact counts for the listed starts, conditional on a direct reply. Replies share histories. Their frequencies give no independent sample of travel times. This test leaves both existing clock comparisons and the **Partial** assessment of [OPH-09](../SCORECARD.md) intact. A further test needs an identifiable signal with independent control of waiting at the sender and receiver. In particular these payments do not supply calibrated inputs to the [opposite return calculation](../../../experiments/return_pairing/README.md).

## Replay

Run from the OPH root with the model dependencies installed. The reader calls the unchanged Folio settlement and delivery functions. The two observers check local versions and both copies of each payment.

~~~sh
python -B -m model.candidate_laws.folio.return_clock.audit
~~~

The first 256 SHA-256 values cover the single-unit releases in increasing stream order. The remaining 512 cover each new stream in turn, lower then higher address first. Each hashes the complete sorted-key JSON delivery with compact separators. The combined single-unit digest hashes the concatenation of those JSON deliveries. The [plan](PLAN.md) fixes the streams and openings.
