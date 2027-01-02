# Two observers put their ticks to the same test

**2b · Level-indexed repair v0.1 · Complete Level 4, stock four.**
At observer 146, the 24th payment from 157 and the 26th from 151
arrive in the **same intake**, number 26. The observers can predict
the coincidence without the two arrival positions. The comparison
uses 24 ticks at 157 and 25 at 146. A tick requires a neighbour who
answers on the first opportunity. Counting every intake fails on
longer records.

This gives a way to transfer a local count on selected stretches.
The duration of those ticks in proper time remains unknown.
The final law remains open.

## What makes a tick?

Call 146 W and one of 151, 157 and 781 V. An intake is an uninterrupted
group of receipts. For each payment match its ordinal among issues to
that neighbour to its ordinal among the neighbour's receipts from the
payer. From an intake close at X find a payment to Y. Require Y to
pay X back in the issue group directly following the intake containing
that payment. Call this a **prompt return**. Close the tick at the
intake containing that return at X. If several neighbours qualify,
use the lowest address. If none qualifies, stop.

* At W use the other two of 151, 157 and 781.
* At 151 use 144 or 148, at 157 use 132 or 158, and at 781 use 782.
* Neither counter uses the W–V contact for a tick. The contacts are
  distinct. All share the same repair rule and traffic.

Take each payment from a positive close of W to V. At W start at
that close. At V start at the intake containing the payment. When
V issues to W after $m$ consecutive ticks, predict a match with the
return completing W's tick $m+1$. Require the outgoing payment for
that last tick and its prompt answer. The [reader](read.py) names
both return tickets by payer and ordinal before looking up their
receiving positions. It can name another comparison further along
the same chains. This is a masked reconstruction from shared books.
It uses reports at the neighbours and need not be available live at W.

## Why the rule works

In the [law](../../../../../service.c) each paid contact goes to the
opposite lane. A nonempty intake finances at least one issue on the
next opportunity. Each uninterrupted block of issues in these nine
books has at most three entries. It cannot cover two opportunities.
To keep paying without intervening income the payer would have to
spend the full allowance of three first. A fourth entry would follow.

Thus an issue from an intake close goes at the first opportunity
following that intake. A prompt turn comes straight back. Two prompt
turns following payments in the same issue block end in the same
intake at the original payer. Neither the order of the issues nor
the priority among incoming doors changes the intake.

For $m=0$ the two routes are W to V and back, and W to a clock
neighbour and back. For each additional tick, insert a prompt
two-payment return on each side before the respective last payment
to W. Both routes still alternate lanes with no skipped opportunity.
By induction the two final payments enter the same intake at W.
The proof uses the service rule. Its observable conclusion needs
only the local books. No service number enters a clock reading.

## What the fresh opening showed

[Fixed before opening 962053](PLAN.md). Count a launch only once in
the coverage column even when it starts many comparisons. The
denominator for return coverage includes every payment from V to W.

| V | Launches covered | Comparisons right | Distinct returns covered | Largest $m$ |
|---|---:|---:|---:|---:|
| 151 | 88 of 409 | 287 of 287 | 99 of 509 | 16 |
| 157 | 90 of 408 | 368 of 368 | 93 of 432 | 24 |
| 781 | 62 of 408 | 77 of 77 | 49 of 284 | 2 |

The 732 comparisons reuse 241 distinct returns. They do not give
732 independent trials. In the opening example, W's second issue
to 157 follows intake one. The remote clock starts on intake two.
At 157 the outgoing payment after 24 ticks is number 24 to W.
At W the 25th tick ends with payment 26 from 151. Reversing intake
priority preserves all calls and results.

Count each intake as a tick instead. For each launch try every
payment back after delivery, through settlement. In the first miss
at 151 the launch follows intake one at W. It arrives in intake two
at 151. Return 91 leaves after intake 108 there. The rule predicts
intake 108 at W. W reads 107.

| V | Wrong using every intake | Wrong placing the first reply one intake later at W |
|---|---:|---:|
| 151 | 95,776 of 105,053 | 93 of 408 |
| 157 | 75,927 of 86,283 | 139 of 408 |
| 781 | 57,374 of 58,549 | 203 of 408 |

The controls cover more calls. **Inside the selected stretches**
counting intakes gives the same answer. The prompt rule identifies
stretches on which the law guarantees success. The 732 matches
check this implication. Comparing [all nine books](DRIFT.md) also
fixes 631 of the 860 gaps at 146. Across each of the nine books
the early window earns over four times as many receipts per
prompt round as the late window.
[Why first replies can change order](OVERTAKES.md)

## Which rate is fixed?

Suppose each local tick lasts a constant $d_W$ or $d_V$ in a proposed
common duration account and the two legs of the W–V exchange together
always cost $b$. Include any fixed handling in those amounts. Then
each coincidence gives

$$
 (m+1)d_W=b+m d_V.
$$

A match at zero fixes $b=d_W$. A match at positive $m$ then fixes
$d_V/d_W=1$. Both occur for each partner. The further matches test
the same prediction. The assumptions about durations are extra.
For instance a common nonlinear increasing change of dates preserves
every coincidence and can change successive durations. A separately
calibrated rate standard would have to distinguish those accounts.

## Replay

Run **python3 -IBS read.py** here for the [nine books](962053.json.gz).
Positive entries are issues, negative entries receipts. The absolute
entry is one plus the other address. Run **python3 -IB acquire.py**
in the native environment with NumPy and a C11 compiler for the
[full replay](acquire.py). It checks both tapes and all nine books
against the decompressed archive. Its SHA-256 is
`3f55f19c5c179ba2f4c394b7e41d47dde96da8b18bc8e58c66d09b9ffafe3a92`.
