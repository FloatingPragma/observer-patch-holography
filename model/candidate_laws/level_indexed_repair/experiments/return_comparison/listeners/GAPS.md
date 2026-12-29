# Recovering an arrival from the other observers

**On nine fresh releases the other contacts gave every missing
arrival date.** This is a relative date in the records of
[level-indexed repair v0.1](../../../SPEC.md). The final law is
open. The clock uses a comparison of settled books. It need not
be available to either party at the instant of receipt.

## 2b · An example from the whole Level 3 sphere

Observer 2297 issues payment 11 to 2302 in its group 15, counting
groups from zero. Which group at 2302 follows that receipt?
Remove all matches between the two stations, both ways. Use seed
1479 and the original panel at 2302 in phase zero. The other
observers supply this path. Read a payment forwards for +1 and
backwards for −1. A backward reading compares two books after
the fact. It sends nothing backwards.

| Station | Group | Step into this entry |
| ---: | ---: | ---: |
| 2297 | 15 | start |
| 2274 | 17 | +1 |
| 2279 | 16 | −1 |
| 2276 | 16 | −1 |
| 2301 | 15 | −1 |
| 2302 | 16 | +1 |
| 2299 | 16 | +1 |
| 2302 | 17 | +1 |

The sum is one. The predicted answer is group **17**. The first
contact calibration would give 16. Opening the hidden match gives
17. The last receipt before that group is 2302's credit 34.

## 1 · Why the comparison works

For the unaligned runs alone, begin with three units at every
working even station and one at every working odd station. Use
ordinary unheld service, no later grants and at most one incoming
payment per door in a receiving visit. A mark is the start of
a nonempty group of consecutive issues. Join a payment's sending
mark to the receiving mark that follows its intake.

The opening even sites each pay twice and keep one. Whenever
a working station with one resident receives r positive payments
in a visit, r is at most three. It issues exactly r at its next
opportunity and keeps one. With no receipt there is no issue.
Induction therefore identifies these marks and joins using just
the compact ordered books. In particular two groups cannot run
together without an intervening receipt. This argument would need
checking again for an initially empty receiver or a funded hold.

For existence, label the opening marks zero in the induction.
Each nonempty subsequent group gets the preceding sending layer's
label plus one. Every intake at a group comes from the same
preceding layer by the alternating payment rule. Consecutive
marks at one station differ by at least two because between two
of its issues in distinct groups another station has to pay it.
This construction proves consistency. The reader uses no layer
number, service timestamp or shared time zero.

For uniqueness of differences, a visible edge u → v requires
a difference of one in this counting convention. Subtract two
solutions. Their difference is constant across each edge, hence
on each connected component. Thus every signed path between
two marks gives the same difference. Disconnected components
may choose different origins. Within one component there is
at most one receiving mark one step after a given issue, since
local marks strictly increase. Check both path consistency and
local ordering before accepting an answer.

If marks k and k+2 in a book are connected at separation four,
the intervening mark is exactly two steps from each. Each gap
is at least two, and the sum exhausts the available four.
Use this only once, on original connected pairs. A separation
of six would also allow unequal gaps. The reader leaves such
a gap alone.

This proves the rule for an answer when the witnesses exist.
Coverage on a finite patch is a measurement. The construction
does not assign a physical duration to an edge. Assigning
different positive durations to successive layers would preserve
all the ticket matches. Equating any of these counts to elapsed
proper time requires independent calibration.

## How much information was withheld?

For each of the twelve contacts remove all its joins in both
directions before constructing the signed graph. Supply the
sending station and group, the intended receiver, the other
matched tickets, and local group boundaries and orders. Use
marks through index 32 where retained. Return a receiving
group only if there is a unique matching date. The held ticket
ordinal, receiving group and the earlier local calibration play
no role in that calculation. The score uses the original
receipt after prediction. This tests an erased correspondence,
with the rest of each local history available. It does not
predict whether a payment will occur.

Use positions from all three phases at 2302 on whole Level 3,
912 on whole Level 4 and 1338 on the bounded Level 202 chart.
The starting hands are the law's seeded draws. The three
panels per release overlap. Counts are checks, not independent
trials. Both traversals gave identical complete records.

| Sample and witnesses | Answers | Wrong | No answer |
| --- | ---: | ---: | ---: |
| Seeds 1479–1481, original twelve | 2,846 | 0 | 3,026 |
| Same issues, one extra ring | 5,691 | 0 | 181 |
| Same issues, two or four extra rings | 5,691 | 0 | 181 |
| Same issues, one ring and interpolation | 5,872 | 0 | 0 |
| New seeds 1482–1484, reversed priority, one extra ring | 5,588 | 0 | 193 |
| New seeds, same ring and frozen interpolation | 5,781 | 0 | 0 |

The first sample contains 3,881 distinct payments. Its
[original test](GAPS_PLAN.md) gave a date for 888 of the
1,630 misses of the group counter on the 22 panels where that
counter passed initial calibration. On five other panels it
failed calibration itself. The [wider comparison](WIDER_PLAN.md)
found an isolated endpoint for each of the remaining 181 cases
with an extra ring. The interpolation rule was developed on
these cases. The [new test](BRACKET_PLAN.md) covers 3,837
distinct payments with 24 observers per panel.

[Reader](gaps.py) · [Unaligned books](unaligned.json.gz) ·
[New books](bracket.json.gz) · [Return measurements](README.md)
