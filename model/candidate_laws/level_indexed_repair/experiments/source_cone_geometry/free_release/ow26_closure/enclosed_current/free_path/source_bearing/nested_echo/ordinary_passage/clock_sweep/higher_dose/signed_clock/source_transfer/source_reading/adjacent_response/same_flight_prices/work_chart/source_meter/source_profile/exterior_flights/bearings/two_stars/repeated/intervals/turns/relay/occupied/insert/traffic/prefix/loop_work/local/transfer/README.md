# How many receipts did the relay record before answering?

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, q97,
seed 1477.** Observer 16 pays 29 and receives a reply two ticks
later on 16’s clock. Did 29 receive another payment in between?
Three reports from 75 reaching 16 determine the answer on the
tested preparations. In 128 of the first 288 settings, whether
the lab paid 48 early gives the wrong answer to that question.

This extends the [original clock comparison](../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../openRSI/switch/CONTACT.md).
The two dates recovered here are credits in 29’s own journal.
No step of the simulator serves as a clock. The final physical
law remains open.

## Two registrations

Choose one of the two [short sources](../README.md), Early or
Late, with the 48-unit pilot at 33. The [plan](PLAN.md) varies
earlier grants at 48, 75 and 81. Keep unused balances until
after answer 95. Give 14 and 48 one further unit each, either
after the closing receipt U57 at 16 or after U58. Let x and y
indicate the earlier choice at 14 and 48 respectively.

Match the 86th payment through door 0 at 16 to its receipt at
29. Match the return through door 1 at 29, number 92, to its
receipt at 16. The start and finish at 16 are 256 and 258 on
Late, 257 and 259 on Early. Read the latest delivered credit of
the registered peer on each numbered return j. Call it Rj with
29 registered and Qj with 75 registered. Each registration gets
a separate copy. All ordinary operations agree across the copies.

The earlier calibration worked with no extra supply at 48 or 75,
even when 81 paid 54. Across the wider panel both original
predictions held together in 72 of 288 cases. For example, with
one earlier unit each at 48 and 75, the hand at 48 can start at
door 0. One spendable unit plus y buys at most two issues. It
cannot reach 29 through door 2. With just the earlier unit at
75 the hand can start at door 2. It reaches 29 even at y = 0.

## What to read at 16

On every copy R87 is 228 and Q87 is 130. Use these earlier
readings as local references. Form a, b and c by subtracting
Q87 from Q89, Q92 and Q94 respectively. At 16 those three returns
arrive on credits 249, 258, 264 on Late. Add one on Early.

* Predict **R91 − R87 = 11 + [a ≥ 6]**. Call R91 the starting
  count r at 29.
* Predict **w = 0** if (a, b) = (6, 11) or if b ≤ 10 and c = 16.
  Otherwise predict **w = 1**. This counts receipts at 29 after
  the incoming payment from 16 and before reply 92.
* The receipt at 29 is **R92 − w**. The issue is **R92**. Check
  both against the two original contacts on 29’s own book.
  The order at 29 is an optional payment from 14, the payment
  from 16, then an optional payment from 48. Thus the receipt
  has count r + 1 + x, and the issue r + 1 + x + w.

For example, R91 = 239 and R92 = 241 permit arrival at 240
followed by one intervening receipt, or arrival at 241 followed
by none. The report of 75 can distinguish them. This works
retrospectively. The last reading reaches 16 six ticks after
reply 92.

| Test | First reader | Revised reader |
|---|---:|---:|
| [Earlier grants](READING.md), including pilot | 288/288 | 288/288 |
| [Direct grant to 54](DIRECT.md) | 40/48 | 48/48 |
| [Combined changes at 54 and 81](CROSS.md) | 24/32 | 32/32 |

The first reader used b = 10 in the second clause. Withhold
both units at 54 through the measurement and set y = 0. The
direct test gives b = 7 and c = 16 with w = 0. We widened the
condition to b ≤ 10 after seeing these eight misses. In the
reserved combination the corresponding b is 9. Only the last
row tests the revision on new data. Counts include duplicate
source preparations. Reversing sender enumeration is a replay.
These are finite checks with exact credits. Any wider domain
needs a further implication or a new calibration.

## Repeating only the distribution

Use separate batches and retain the same distribution of r and
w in them. A common preparation mixture suffices. Group the R
batch by R91 and the Q batch by the predicted r. The group
masses T must agree. In each group measure masses b₀ and b₂ for
R92 − r − 1 equal to 0 and 2 in the R batch, and p for w = 1 in
the Q batch. Use masses relative to the whole batch throughout.

| x | w | Mass | Receipt, issue at 29 |
|---:|---:|---:|---|
| 0 | 0 | b₀ | r + 1, r + 1 |
| 0 | 1 | p − b₂ | r + 1, r + 2 |
| 1 | 0 | T − b₀ − p | r + 2, r + 2 |
| 1 | 1 | b₂ | r + 2, r + 3 |

The two extreme outcomes give the diagonal. Subtraction from
p and T gives the other two. Sum the masses for identical date
pairs over r. This recovers the joint distribution in the R
batch without pairing individual trials. Within each group
b₂ ≤ p ≤ T − b₀ is necessary and sufficient for these summaries.
All eight point masses occur. For noisy frequencies the error
of each entry is bounded by the sum of the absolute errors of
the terms in its expression. Passing the inequalities alone
cannot certify that the batches came from the same mixture.

For a concrete test take the 72 equally weighted grant choices
in the first panel at either launch. These are the numbers of
trials predicted from the two separate histograms. The original
entries at 29 give the same six counts.

| Receipt at 29 | Reply on the same credit | Reply one credit later |
|---:|---:|---:|
| 240 | 2 | 14 |
| 241 | 6 | 30 |
| 242 | 4 | 16 |

This gives 60 replies with an intervening payment and 12 without.
All 72 round trips still span two receipts at 16. Pricing each
receipt at 29 by the same positive duration would assign two
different waiting times. With equal round trips in duration,
that would require a compensating change in travel or processing.
The records alone leave the split open.

## How much information is needed?

With the reference levels known, no two of the 27 reports
received at 16 from U52 through the close containing reply 95
determine w on the 288 cases. The [reader](read.py) even lets
the first value choose which later credit to examine. Over all
three tests the successful triples among Q87 through Q95 for
(r, w) are (89, 92, 94) and (89, 93, 94).

For separate batches retaining just R91 and R92 on one side,
35 of the 36 fixed pairs of Q replies in that nine-reply
window allow identical summaries on two trials with different
waits. The remaining pair, Q92 and Q94, also fails for mixtures.
On Late, take equal parts of the following grant settings,
written (s,m,z,x,y).

* (0,1,1,0,1) and (1,2,0,0,1)
* (0,2,0,0,1) and (1,1,1,1,0)

Both give the R pairs (239,241) and (240,242) and the Q pairs
(141,145) and (144,146). On the branch with reply count 242
the actual receipt at 29 is 241 in the first mixture and 242
in the second. This lower bound concerns the stated readings.

## What remains to calibrate

[Observer 7](OTHER_PATH.md) can also use a different registered
peer to distinguish two preparations hidden by later funding.
[Observer 75](ROUTES.md) can count occupied receipt groups on
two paths. Neither measurement fixes how long a credit took.
Even on the original mixed pair, [different assignments](../../../issue_pair/reverse/INTERVAL.md)
of travel and processing remain compatible with the records.
The verified wait is zero or one intervening **receipt**. A
physical range, a proper delay and a gravitational source
calibration remain open.

## Replay

Run `python3 -IBS test_transfer.py` here for the offline checks.
[read.py](read.py) compares the two ends of both contacts with
the earlier and revised predictions. [acquire.py](acquire.py)
produces the [288 comparisons](contacts.json.gz).
[direct.py](direct.py) produces the [direct changes](direct.json.gz)
and [combined changes](cross.json.gz). In the settlement
environment run each acquisition with `python3 -IB`, then run
`python3 -IB direct.py --cross`. The archives contain the local
journal segments, prior digests, ordered words and U57 cuts.
The grants, cuts and registration choices are laboratory inputs.
