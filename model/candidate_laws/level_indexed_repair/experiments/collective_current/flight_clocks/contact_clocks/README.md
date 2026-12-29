# Who paid in the same intake?

**Observer 0 received its 501st payment from 3. Observer 8 predicted that
7 joined it and 5 did not. Observer 10 gave the same answer.**
Both predicted that 5 and 7 had each already paid 500 times. We disclosed
the paired receipt at the reference listener and stopped 0's journal
after the second calibration intake. This example uses the bounded
Level 202 opening with hand seed 7453, stock six and ordinary priority.
The two comparisons share the target and can reuse witnesses across
tests. Within either test the two sets of witnesses are disjoint.

The experiment ran [level-indexed repair v0.1](../../../../RULE.md).
It reconstructs a missing record from other records after settlement.
The [free storage test](storage/README.md) applies the comparison to
a unit that can pay for a task. Independent calibration of proper time
and the final repair law remain open.

The [traffic comparison](widths/README.md) lets the interval depend
on the number of receipts at each end. Three disjoint groups recover
the same return unit on the complete Level 0 sphere.

## 2a · What the listeners predict

A sender pays two listeners L and R in the first three issues after
receiving work. Use the first two such broadcasts to align the
listeners. For each later broadcast give the estimator the receipt
number at L. It knows the payment to R was made. It gets neither
the payment number on that wire nor R's book beyond the end of
the second calibration intake. An intake is an uninterrupted group
of receipts.

For **each** of R's other two suppliers, predict how many times it
paid R before this intake and whether it joined the intake. Count a
complete answer only if both counts and both presence decisions follow.
On the example above the answer is (500, no) and (500, yes). After the
reveal, the three receipts in each of 0's first two intakes and the
two in its 501st explain why counting one tick per receipt can give
a different comparison from counting one tick per intake.

| Preparation | Later pairs | Complete by forward paths | Complete allowing signed paths | Two reference listeners both answered / eligible |
| --- | ---: | ---: | ---: | ---: |
| Whole Level 0 | 970 | 854 | 870 | 414 / 422 |
| Whole Level 1 | 5,934 | 5,260 | 5,502 | 2,550 / 2,656 |
| Whole Level 2 | 22,666 | 18,092 | 20,078 | 8,170 / 8,892 |
| Bounded Level 202 | 20,004 | 17,492 | 18,352 | 8,446 / 8,770 |
| Total | 49,574 | 41,698 | 44,802 | 19,580 / 20,740 |

The signed comparison gave 91,342 single-supplier answers. All agreed
with the withheld records, including the 1,738 answers without a second
supplier prediction. Both references agreed whenever both gave a complete
answer. A forward path follows payments from the anchor. A signed path
can also work backwards from a later comparison. Both methods have
access to the private witnesses' complete books. A later offer can
exclude a payment in an earlier gap. These are retrospective tests.

The [plan](PLAN.md) gives the openings and enrolment. Of 192 panels,
four had fewer than three pairs. On 18 more the signed comparison
could not connect the two anchors on both sides. All these losses
occurred at stock two. Only **964 of 2,478** later pairs there gave
complete signed answers. Changing the priority reversed the order
within intakes and gave identical forecasts. The counts pool repeated
uses of the same records, including both priorities. They describe
coverage on this finite sample. They do not measure independent
success probabilities.

## 2b · What agreement requires

Each side uses only the stations nearer to that listener within three
contacts after removing the sender. Ignore ties. Payments crossing the
edge of that set keep their direction and place in the local record.
The sender's book establishes pairing before the comparison. The
decoder sees only the private books, L's receipt numbers and R's
first two anchor numbers. The [derivation](CLOCK.md) allows a different
unknown constant delay in every direction. Calibration uses matches
from at most the first eight intakes at each end. No later comparison
adds a calibration equation.

On the 44,802 complete signed answers exactly one of the two suppliers
joined 7,222 times. Predicting both always joined missed 8,636 times,
predicting neither missed 43,388 and repeating the second anchor's
pattern missed 8,542. Extrapolating both cumulative counts through
the intake from two calibration points gave the following failures.

| Variable used for affine extrapolation | At least one count wrong |
| --- | ---: |
| L's receipt number | 27,894 |
| L's intake number | 24,510 |
| Number of the paired broadcast | 25,602 |
| Sender's payment number to R, given only to this control | 25,256 |

Moving the answer to the next pair failed all 44,794 comparisons
with a successor. Removing the early circuit relations left this
path estimator with no complete answers. Other estimators can use
additional information. In particular, neighbours can hear from R
after the cutoff. The forecasts use their recorded activity when
grouping later receipts.

## What does the modular dial read?

The [law's dial](../../../../DETAILS.md) advances the supplied modular
parameter by 2π/(3 ln 3) per receipt. At credit c its bright sector
is c modulo three and its winding is the integer quotient by three.
Can L predict **both** at the withheld receipt of R?

Give the estimator one additional order bit per signal from the sender
and R's receipt priority. Let b be one when the sender paid L before
R and zero otherwise. On the sender's two wires the issues alternate
after removing its third door. Each enrolled pair is consecutive in
that restricted sequence. If i and j are the respective wire ordinals,
j − i − b is therefore constant. The first pair fixes this offset.
Read i at L. Compute j from the offset and b. To obtain R's credit
add the preceding counts from the two other suppliers and one for
each co-arrival ahead of the sender in R's priority order. The
[estimator](pointer.py) receives no later wire ordinal at R.

On the first set this gave the dial at all 44,802 complete answers.
We then froze a [separate four-opening test](POINTER.md) at stock
four. Both the bright sector and winding agreed on **9,021 of 9,817**
later signals, with 796 abstentions and zero errors. Keeping b at
its initial value missed 2,102 of the called readings. On those
same calls a fixed affine conversion from the first two pairs of
receipt credits failed 5,771 times. A single affine transfer between
the two supplied dials thus fails on these signals. The extra order
bit and the two private timing comparisons predict the reading.
The [calibration to physical modular flow](../../../../SPEC.md)
still requires an independent instrument on the same events.

## Replay

Run these commands here with Python 3. The first four use only the
standard library. Acquisition requires NumPy and the native Linux
service. Adding `--scalar` checks all 14 output arrays of the independent
executor, including the 88,993,420 journal entries, in addition to
reversing the traversal.

```sh
python3 -IBS forecast.py
python3 -IBS score.py
python3 -IBS rank.py
python3 -IBS pointer.py
python3 -IB acquire.py --scalar
python3 -IB acquire.py --pointer --scalar
```

[Books and settlement fingerprints](books.json.gz) ·
[Frozen answers](forecast.json.gz) · [Reader](compare.py) ·
[Independent scoring](score.py). The scoring script checks both
uncompressed SHA-256 digests before comparison. The opening controls,
observer rosters and their compact addresses are in each record.
The [additional books](pointer-books.json.gz) hold the individual
settlement fingerprints for the [dial answers](pointer.json.gz).
