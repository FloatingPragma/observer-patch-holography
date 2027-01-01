# What 46 can predict before it knows the earlier history

**2a and 2b · Bounded Level 202, seed 1477, q97, retained at25.**
Observer 46 predicts who will pay it next in **24 of 24** reserved
cases. Its reading identifies the earlier relay choice in **20 of
24**. Even the best retrospective decoder of this local record can
only reach 21. The difference matters for what observers can agree
on. Two histories can give the same answer to the next question
and different answers to a later one.

## One more receipt

Keep the [three earlier preparations](../dormant/README.md).
Before buyer 52 starts, allow one payment at 268, one at 270,
or neither. Remove all detector flags. On clearance, supply
twelve ordinary purchases at one chosen buyer. Observer 46 sees
its own issues, incoming payers, receipt credits and the latest
counts delivered from two reporters. It receives no grant number,
signal of clearance or laboratory answer.

With reporters 0 and 5, the first receipt at 46 in all cases
comes from 31 on credit 90 with reports 156 and 166. The
[reserved comparison](PAYER_PLAN.md) asks 46 to use the **next**
receipt at 91 to predict the payer at 92 and identify the earlier
issue. The closing buyers are 1, 2, 6, 12, 29, 50, 27 and 71.
Here are all the answers on those eight programs.

| Payer at 91 | Report from 5 | Predicted issue | Actual earlier issues | Predicted payer at 92 | Correct payers |
|---|---:|---|---|---:|---:|
| 27 | Any | 268 | 5 at 268 | 31 | 5/5 |
| 71 | 167 | Neither | 8 neither, 1 at 270 | 27 | 9/9 |
| 71 | 166 | 270 | 7 at 270, 3 at 268 | 27 | 10/10 |

The payer alone makes the next-contact prediction here. The
extra count helps with the earlier issue. These are deterministic
cases. The table gives no independent frequencies or universal
transition law.

**How much could any reader learn?** Through the receipt at 91,
including the intervening issue and both reports, the control
and 270 histories coincide for closing buyer 29. The 268 and
270 histories coincide for each of 50 and 71. Even disclosing
the closing buyer therefore costs at least three errors in the
24 earlier-issue answers. Taking the most frequent preparation
for each exact local record achieves 21 without that disclosure.

For buyer 29 the first pair stays identical for twelve receipts
and the intervening issues. At 102, 71 pays 46 with report 167
from 0 in both. The report from 5 reads **177 on control and
178 after 270**. The distinction is observable on that instrument.
For buyers 50 and 71 the second pair already separates at 92,
despite agreeing on the payer. No change of time coordinates can
erase these comparisons of the same identified counts.

## Why keep both reporters and the payer?

* **First test.** With 0 and 25 reporting, [two initial trains
  and five reserved ones](RELAY_PLAN.md) let 14 at 162, 31 at
  108 and 46 at 93 independently recover the earlier issue.
  All 45 reserved readings agree with the forecast. On those
  seven programs the first three receipts at 31 are identical
  across the three pasts. At 46 control and 270 agree on the
  first three. At 14 control and 268 agree on the first four.
  Those ambiguities include the intervening issues.
* **Change the closing buyer.** On 0, 3, 5 and 25 the same
  decoder gets only **18 of 36**. After 268 paid, it misses
  with 0, 5 and 25. After 270 paid, it misses with 3, 5 and
  25. With 25 after 270, 14 reads 161,122 while 31 and 46
  read 159,119. Keeping the same local dates need not select
  the same news.
* **Change the instrument.** [Register 5 in place of 25](EARLY_PLAN.md)
  from the opening. Every payment, date and report from 0 agrees
  across the two instruments on all eleven programs. The new
  column agrees with replay from the earlier books. The count
  from 5 on credit 91 at 46 separates the original seven
  programs' preparations and gives **10 of 12** exact predictions
  on the next four. The two misses motivate keeping the payer
  in the final test above.

## When can 31 first know?

On buyer 52's single path, 31 receives payments 15, 17 and 31
and issues payments 16, 18 and 32. In the control, the first
visits to 221, 270, 219 and 268 are payments 39, 40, 131 and
132. The extra issue affects only its two endpoints before
launch. Induction along the first 32 transfers gives the same
issues and incoming news in all three cases, for any fixed
passive reporter. The [replay](relay.py) also checks every
reconstructed column through credit 107 on all nineteen programs.
A closing purchase begins only after the initial path ends.

Thus **108 is the earliest possible receipt at 31** for a
distinction on this protocol. The first seven programs attain
the bound with 0 and 25 reporting. Observer 46 already separates
the three cases on credit 91 in those programs with 5 reporting.
The numbers 91 and 108 belong to different observers. These are receipt counts on each
observer's clock. They do not split a duration into travel and
waiting or identify a gravitational time shift.

## Replay

Run **python3 -IBS relay.py**. The [reader](relay.py) reconstructs
the incoming reports and local histories from the original [relay
books](../dormant/README.md) and the [initial](relay.json.gz),
[reserved](relay_held.json.gz), [changed](relay_new.json.gz),
[reporter 5](relay_five.json.gz) and [next-contact](relay_payer.json.gz)
records. Run **python3 -IBu relay_native.py** with the native build
and NumPy to repeat [both service orders](relay_native.py).
