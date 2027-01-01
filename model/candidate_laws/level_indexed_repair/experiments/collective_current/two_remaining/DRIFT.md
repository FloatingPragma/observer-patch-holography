# How steady must the transfers be?

**Two intervals with the same three credits can have different lengths.** For observer 129376 on opening 86059, the later interval must be longer if the disagreement between repeated transfers stays below one thirteenth of the first interval. At exactly that bound the two lengths can agree. The records alone do not measure that disagreement in physical time.

These are ordinary openings of [level-indexed repair v0.1](../../../SPEC.md). The final law remains open. This comparison extends the [exact repetition test](WORDS.md). A [separate comparison](PREFIX.md) tests clocks with access to the whole local history up to a mark.

## 2a · What the readers compare

Use the [two archived groups](REPLIES.md#reproduce-the-comparison) from seed 86057 through 86068. The laboratory prepared stock four, placement one and random starting doors, with no later grants. We use the same three triples of identical words and the same three-contact panels as in [the earlier calculation](WORDS.md). The native preparations, locality argument and limits of the retained books are unchanged.

Each reader groups consecutive receipts into an intake and marks its completion. A word consists of the ordered receipt bytes and the immediately following issues, including the payload bits. The readers can use those issues retrospectively. Every issue run in the selected books has at most three entries. At the end of a book a missing outgoing group is recorded separately as empty. Nothing is inferred about the unrecorded next issue.

Match payments by direction and ordinal from the opening. Check their payloads. Compare transfers whose sender and receiver have an intake mark and whose sender issued in the group immediately following its mark. Two occurrences have the same type when they use the same directed contact with the same words at both ends.

## 2b · A comparison without a common origin

Give each reader strictly increasing dates for its intake marks, in comparable units. Require a choice of origins that puts each matched transfer in forward order. For two occurrences of one type, let the sender mark them at \(a,c\) and the receiver at \(b,d\). Their disagreement is

\[
 |(d-b)-(c-a)|=|(d-c)-(b-a)|.
\]

The left side uses two local intervals. The right side writes the same quantity as a change in transfer delay, including handling. Each reader can shift its origin freely in this comparison. Let \(D\) be the largest disagreement over the selected panel. This is an absolute difference of intervals. A bound on \(D\) in units of one short gap need not give the same fractional error on a long comparison.

At the central reader call the intervals between the three marks \(X,Y\), in order. The table gives the **smallest possible \(D/X\) for which \(Y=X\)**. In the last row the ten additional observers come from the same opening, with no comparison across preparations.

| Seed | Observer | Credits | Books | Bound on \(\lvert 2X-Y\rvert\) | Minimum \(D/X\) at equality |
| --- | ---: | --- | ---: | ---: | ---: |
| 86059 | 129376 | 105, 108, 111 | 18 | \(13D\) | \(1/13\) |
| 86065 | 123596 | 122, 125, 128 | 19 | \(33D/2\) | \(2/33\) |
| 86067 | 129376 | 73, 76, 79 | 18 | Undetermined at \(D=0\) | 0 |
| 86067 | 129376 | 73, 76, 79 | 28 | \(39D\) | \(1/39\) |

The extra registers are 123586, 123596, 123609, 129317, 129323, 129338, 129340, 129343, 129388 and 129406. We selected them after looking for a constraint on the larger panel. Sharpness applies to each listed set of comparisons. Including further books, longer histories or additional timing requirements can change it.

### Why these cutoffs are exact

In the [certificates](drift.json), each term gives a sender, its intake index starting at zero, a receiver and an integer weight. Multiply the transfer delay by this weight. The weights sum to zero separately for each type. So within one type we can subtract its smallest delay from every delay without changing the sum. All remaining values lie between zero and \(D\). If the positive weights sum to \(p\), the absolute value of the sum is at most \(pD\).

Adding the coefficients at each mark leaves \(m(2X-Y)\). The pairs \((m,p)\) in the three constrained cases are \((1,13),(2,33),(2,78)\). This proves the bounds. For \(Y=X\), it implies \(D/X\ge m/p\). Every case also has a list of integer dates, one row per reader. The [checker](drift.py) verifies the local orders, the direction of every matched transfer, the equal intervals and the maximum disagreement over **all** types. These dates attain the listed thresholds.

As a second assignment the checker gives every immediate transfer one unit and preserves local order. This yields \(X=2,Y=4\) and \(D=0\) throughout. The assignment is a witness of consistency. It supplies no calibration of a service step.

### Can a fixed price per receipt keep the transfers steady?

Allow a different positive rate at each home. Set a central credit to one and the neighbour's to \(r\). Suppose repeated transfers on their common contact give spans of \(m,n\) credits at the centre and the neighbour. If their discrepancy is at most \(e\), then \(|m-rn|\le e\). For any second pair \(p,q\), elimination gives \(e\ge(mq-pn)/(n+q)\). Maximize over ordered pairs. The reader verifies that the rate \((m+p)/(n+q)\) for the maximizing pair attains that bound on every comparison for this neighbour. The neighbours can choose their rates separately.

| Seed | Limiting neighbour | Two pairs of spans | Its rate | Least worst discrepancy divided by the three-credit gap |
| --- | ---: | --- | ---: | ---: |
| 86059 | 129383 | (48,49), (45,54) | 93/103 | 129/103 |
| 86065 | 123599 | (81,66), (81,72) | 27/23 | 27/23 |
| 86067 | 129289 | (75,54), (21,19) | 96/73 | 97/73 |

These optima concern incident comparisons only. Other contacts or causal constraints can impose further restrictions. Each fixed-rate fit already incurs a disagreement larger than the first gap. The calculation does not assume that proper clocks run at constant rates relative to one another.

Run `python -IBS drift.py` here. The search used linear optimization to find sums and dates. Verification needs only the Python standard library and exact arithmetic. The independent physical comparison still needed is a bound on the variation of transfer delays for the proposed clock, including changes in handling.
