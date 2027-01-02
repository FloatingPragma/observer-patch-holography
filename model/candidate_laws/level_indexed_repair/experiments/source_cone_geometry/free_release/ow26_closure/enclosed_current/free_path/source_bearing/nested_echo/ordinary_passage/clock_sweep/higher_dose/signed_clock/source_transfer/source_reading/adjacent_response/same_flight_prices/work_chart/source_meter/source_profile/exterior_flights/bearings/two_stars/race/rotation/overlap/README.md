# When two payments overlap, which intervals can still agree?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202, seed 1477.**
Observers 8 and 38 can each show the same local journals on two trials.
Ask 21 to match four particular payments. On one trial the exchange
with 8 encloses the exchange with 38. On the other the order is reversed
at 21. **No common change of units preserves the two endpoint intervals
and the sum of the four flight durations.** We can still predict a
specific report at 3 from the records at 8 and 21.

[Opening and source controls](../../RADAR.md) · [Serial limits](../extended/README.md)
· [Journals](records.json.gz) · [Checks](read.py)

## What the observers compare

Take A and C separately, before the alternating train. Compare a single
unit at 12 with a unit at 36 followed by one at 12 just after 21's second
new issue, to 38. These are supplied releases. Use each observer's own
receipts and issues. Match tickets by issuer, recipient and directed
ordinal from the beginning of their books. Letters below name events.
Numbers in the table are local journal positions, starting at zero.

| Ticket | Events | 12 alone | 36 then 12 |
|---|---|---|---|
| 8 → 21, no. 19 | a → b | 112 → 75 | 112 → 79 |
| 21 → 38, no. 13 | c → d | 78 → 73 | 78 → 73 |
| 38 → 21, no. 13 | e → f | 76 → 79 | 76 → 81 |
| 21 → 8, no. 14 | g → h | 80 → 113 | 80 → 113 |

Through h and e, the ordinary books at 8 and 38 respectively match
between trials. Each still matches on a separate copy registering 21.
At 8 the reports of 21 on receipts 55–57 read 37, 37, 40. At 38
the reports on receipts 37–38 read 39, 39. Neither reader receives the
information that would distinguish the two orders at 21 in this comparison.

Consider any additive dating of these events for comparing accounts.
It must respect local order and positive travel from issue to receipt.
Use X = h − a at 8, Y = e − d at 38, and let G be the sum of the four
directed travel intervals in that account. Cancellation gives

    X − Y − G = (c − b) + (g − f).

| Trial | Order in 21's own book | (X − Y) / G |
|---|---|---|
| 12 alone | b < c < f < g | greater than 1 |
| 36 then 12 | c < b < g < f | less than 1 |

Even allowing zero time between a receipt and an issue leaves the
first case strictly above 1 and the second at most 1. The first b to c
includes receipt 38 to receipt 39 at 21. Origins and a common rescaling
within each copy leave the comparison unchanged. This does not select
a dating or require observers to share a clock.

## Why more waiting cannot save the serial fit

Suppose the same directed flights and handling waits on the same
incoming and outgoing contacts transfer between trials in one unit.
Allow any positive flight per direction and any nonnegative wait per
turn. The proof works even if flights also use their directed ordinals
and handling uses the repeated local signed histories and funding on
the matched legs. Keep separate the extra information in other observers'
books. These hypotheses fix G. They also fix Y. The entire 22-flight
excursion from c to f repeats with matching internal payment prefixes,
including the portion from d to e. Consequently X must be longer on the
single release. Waiting at 21 can be arbitrarily long on either trial,
subject to its own record order.

Now compare the first two gaps at 3. Its full journal with 8 registered
matches through receipt 97. The first gap, 95 to 96, follows the same
ten flights through 0, 7, 16, 18 and 9 with the same local turns. The
second, 96 to 97, has identical parts before a and after h, going from
3 through 8, 19 and 8, then back from 8 to 3. The only remaining
interval is X. So the second to first gap ratio at 3 must differ,
although the registered books match. **No finite wait ceiling, or even
unbounded choice of a fixed table, can preserve that ratio.** This is
the extra requirement that the [serial comparison](../JOINT.md) tested.
Allowing durations to depend on other evidence, including the order
recorded at 21, remains possible.

Stopping without the second grant reproduces the 36-only books.
Moving the purchase to the first new issue at 65 gives c < b < f < g.
Moving it to the first at 92 puts h before a at 8. On opening B,
12 alone never pays 21. The order proof applies to A and C.

## Predicting a report without a clock conversion

When 8 pays 3 at receipt 97 carrying 8's receipt 57, ask what 3
will report about 38. Compare separate passive registrations on
matched copies, checked for the same purchases and ordinary payments.
These are predictions of withheld content conditional on the contact.
The comparison need not be available to any one observer in advance.

1. At receipt 57 of 8 read the latest reported receipt of 21, either 40 or 41.
2. At that receipt of 21 read the latest report of 38.
3. Predict that number at receipt 97 of 3. Withhold the direct report of 38 at 3.

The two reports give a causal lower bound. Each step passes along the
latest known receipt. Another path to 8 or 3 could bring newer news.
The replay independently propagates the largest credit over **all**
matching tickets and local predecessors, starting with the full opening.
On this panel the bound is exact for every eligible contact.

| Per opening, A and C separately | Eligible / tested | Next issue immediately after 57 | Right via 23 | Right via 21 |
|---|---:|---:|---:|---:|
| [Move the release of 12](phase_plan.md) | 39 / 39 | 31 | 39* | 39 |
| [Change the donor after issue 8](test_plan.md) | 31 / 32 | 23 | 26 | 31 |
| [Change the donor after issue 10](later_plan.md) | 31 / 32 | 27 | 26 | 31 |

Here the cut counts payments on the single 36 route, from zero to 38.
It specifies when to insert the second grant. The eighth is 21's second
issue and the tenth is 23's first. On ten cuts, 15 through 24, the
payer at 8's receipt 57 changes from 21. On eight cuts an issue
intervenes at 8 before the payment to 3. These are different tests.

\* The first forecast used 8's report of 23. Values 53 and 56 predicted
35 and 38 on 11 and 18 cuts. The rule 54 predicts 37 was added after
seeing the remaining ten. For changed donors it fails at 59, 61, 86
and 119 and gives no answer at 23. At donors 38 and 119 the signed
suffix at 8 is 504132 in both cases, with the same reports of 23
(53, 53, 54) and of 21 (40, 40, 41). The answer at 3 is 37 versus
38. Its preceding receipt already differs.

The comparison through 21 was selected after the second panel and
fixed before the last. It passes **62 of 62 eligible new trials**
and 202 of 202 including development. On each changed-donor panel
the second grant at 8 changes the payer at 3 to 10 or 0. Forcing the
same shortcut there gives 35 where 3 reads 37. These are deterministic
checks on related openings. They distinguish two accounts of the
records without establishing physical flight time, a metric, or gravity.

Run `python3 -IBS read.py` here. For native verification use the model
Python with NumPy and run `acquire.py`, `phases.py`, `second.py` and
`later.py` without arguments. Each checks both traversals against its
archive. The last three check the corresponding plan digest.
