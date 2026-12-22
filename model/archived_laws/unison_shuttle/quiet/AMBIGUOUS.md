# Can observers distinguish two legal routes of the same cancellation?

**Yes, on a conditional comparison.** In L2-244191, homes 0 and 319 can
compare two accounts of what happened on active label 27 at corner 155.
A double at 101 and a vacancy at 103 disappeared. One account sends a
unit straight from 101 to 103. The other sends it along
101 → 109 → 111 → 108 → 102 → 103. Both fit the actual appointment
order, entering loads, unchanged exterior transactions, all crossing
winners and the same final loads. This is a list of net transfers.
The vacancy and double can move toward one another.

With the interior transfers hidden, the next twenty writes favour
the five-contact path by **7.48 detector errors** from the midpoint
(expected 7.80). Restricting the meters to those outside all six
source homes still gives 6.15 (expected 5.99). The next write alone
gives 1.09. Unmasking the transfers confirms the five-contact path.

[Plan](AMBIGUOUS_PLAN.md) · [Reader](ambiguous.py) · [Every event](ambiguous.json)
· [Checks](test_ambiguous.py) · [Instrument model](../relay/loops.py)

## 1 · Which alternatives survive?

This follow-up reuses two archives after seeing the first selections.
For every qualifying quiet cancellation on each archive from active
label two through consent, test both routes. At each contact insert
the candidate signed transfer in the recorded order. Keep the exterior
transactions and zero crossing transfers. Require all loads in range
and both outputs within one of each other. A differing fair sign on
an interior or crossing contact is allowed. The report lists any
necessary changes to crossing winners as `border_flips`. The independent
check applies the same paths sequentially in the full priority order.

| Archive | Histories | Cancellations | Both legal | No later meter | Readable with both crossing sign sets unchanged |
| --- | ---: | ---: | ---: | ---: | ---: |
| Quiet | 12 | 161 | 43 | 1 | 16 |
| Earlier pilot | 8 | 131 | 25 | 4 | 7 |

Every history supplied at least one legal pair. The recorded contact
words can settle the question directly. Masking them tests how much
information later meters retain about the particular hidden current.

## 2a · Conditional meter check

Use the [same decoder](PLAN.md) on the two sealed deliveries per history.
Each active write uses the reference interval π/(6 log 3). Count a
history once. The reader uses first opening differences and all other
observed currents to forecast independent opening averages and loop
reports on up to twenty subsequent labels. Only the first label's
forecast needs no subsequent current. In the file a positive score
favours the first route. The expected distance from the midpoint is
half the reported gap in detector errors.

| Readable cuts | Count | Correct side, all meters | At least five errors, all | Expected at least five, all | At least five, outside |
| --- | ---: | ---: | ---: | ---: | ---: |
| Quiet, twenty writes | 38 | 38 | 38 | 38 | 34 |
| Quiet, shorter window | 4 | 4 | 1 | 1 | 1 |
| Quiet, equal route lengths | 13 | 13 | 12 | 12 | 11 |
| Quiet, longer route taken | 7 | 7 | 7 | 7 | 7 |
| Earlier pilot, twenty writes | 21 | 21 | 19 | 20 | 16 |
| Earlier pilot, equal lengths | 3 | 3 | 3 | 3 | 3 |
| Earlier pilot, longer taken | 5 | 5 | 4 | 5 | 3 |

The length rows overlap the window rows. Histories can supply several
overlapping windows. No pooled significance is inferred. For nine quiet
and three pilot cuts, neither crossing signs nor choosing the shorter
path can identify the true route (ties or longer). All twelve clear
five errors even outside the source. The source loop alone never clears
five. The next label alone chooses correctly on 35/42 quiet and 14/21
pilot cuts, with expected distances 0.76–1.09 and none clearing five.

**Numerical check.** Moving every initial contrast one floating-point
spacing away from zero changes no choice or five-error classification.
Across all panels the largest score shift is below 0.00034. The latest
readable pilot starts at label 105. The latest quiet cut at 63 has
twelve later readings and scores 4.9944, below threshold. All correct
full-panel residual tails exceed 0.01/63. This checks a specific
rounding perturbation. Coarser physical instrument precision remains
open.

## 2b · Scope

Both receivers use the same shared comparisons. The alternative fits
the release constraints. It need not produce the same subsequent path.
This is a conditional test of a record of past motion. It supplies
neither an independent future trajectory nor a spacetime distance.

Run `python -m model.candidate_laws.unison_shuttle.quiet.ambiguous`
and `python -m model.candidate_laws.unison_shuttle.quiet.test_ambiguous`
from the repository root.
