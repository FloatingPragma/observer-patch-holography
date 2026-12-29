# Which neighbour pays first after a one-unit change?

**Four ordinary books predicted the first extra payment from a
neighbour in all 32 eligible fresh comparisons.** Three payments
went back to 0 and 29 reached an outside observer. In 16 cases a
different neighbour made the payment from the one that first
received the extra unit.

This is a test of a collective difference on level-indexed repair
v0.1. The laboratory can compare two copies with identical opening
data through a specified cut. The first copy tells the experimenter
what to expect on the funded copy. No observer has access to both
histories in a single settlement. The final law remains open.

[Short forecast](SHORT_PLAN.md) · [Local storage](LATER_PLAN.md) ·
[First additional issue](STAR_PLAN.md) · [Reader](read_short.py)

## 2a · A payment missing from the dial

On the [clock openings](DIAL.md), 0 usually receives from 3, 5
and 7. At the first short intake only 3 and 7 pay. What does 0
do next? The answer depends on its own previous issue. Count the
three opening units above the one retained, add all recorded
receipts and subtract all recorded issues. Use the cyclic successor
of the last paid side. The ordinary books give two available units
at 0. The comparison copy gets one more from the laboratory.

On each of the 33 openings in the first test, stop on the first
nonempty intake of fewer than three payments at 0. All had width
two. Before resuming, read the books within eight working contacts
of 0 and predict their next entries, including the payloads. Reduce
the radius by one on each exchange, so every payment needed for
the next intake has a known source book. Test both predictions on
the actual service. This uses a supplied joint cut. Observers do
not read a global time.

| Stock four, seeds 7481 to 7491 | Entries on both copies | First neighbour issued more | First neighbour still paid three |
| --- | ---: | ---: | ---: |
| Whole Level 1 | 23,524 | 9 | 2 |
| Whole Level 2 | 28,624 | 4 | 7 |
| Bounded Level 202 | 29,378 | 2 | 9 |

The two predictions matched all 81,526 entries. The first receiver
v sees two payments on the ordinary copy and three on the funded
copy. Its receipt count changes. The counts from the two payers
other than 0 agree. If v already has r units above the retained
one, the ordinary and funded issue counts are min(3, r + 2)
and three. Always passing on the extra payment fails in 18 cases.

To follow a missing payment through consecutive reports, take only
books with every expected receipt and issue block represented in
the supplied window. Require two ordinary and three funded issues
at the sender and two ordinary and three funded receipts at the
chosen receiver. Stop at any ambiguity. On seeds 7483 and 7487 at
bounded Level 202 the differences appeared at 5, 14, 29 and 48.
Our shrinking window ended before the next receiver could confirm
the comparison. On some whole Level 1 runs another payment was
missing at the same intake. The measurement of a difference gives
no assignment of individual units through such a meeting.

## 2b · The stored difference changes address

Read the first neighbour's two books through settlement. With
identical later inputs and a full issue on every intervening
opportunity, the ordinary balance falls by the number of receipts
missing from each full intake. The initial reserve r can cover r
missing payments. Once the cumulative shortage exceeds r, one
extra unit would permit one more issue.

The later inputs changed first in **all 18** cases with storage.
The first receiver got a payment from 0 on the ordinary copy which
it missed on the funded copy. At this comparison its cumulative
credit and debit counts agreed between copies, even though its
older records still differed. At bounded Level 202 this occurred
on the 27th through 34th local intake after the cut. In the
same comparison another neighbour gained a payment from 0.
The issue that would have revealed storage at the first receiver
never came under the stipulated equal inputs.

### Predict the first additional issue

Take the ordinary books of 0 and its three neighbours. Until one
of the neighbours makes an additional payment, 0 receives the
same payments in both runs. Its first dispatch was two on the
ordinary copy and three on the funded copy. It now has the same
balance on both and pays the same number on both each time.
The streams of paid sides follow the same cyclic order. The
funded stream stays one entry ahead.

Consequently the cumulative differences in what the neighbours
receive from 0 are always one at **the next ordinary side** and
zero at the other two. Call its receiver the holder. Extra
receipts and missing receipts can change which neighbour is
the holder without any direct transfer between those neighbours.
While all their issues match, each neighbour's balance difference
is precisely the difference in its receipts from 0. When the
holder would pay fewer than three, it will pay one extra unit
through its next unused side. This proves both the first issuer
and the payee. Only routing and counts enter this argument.
Payload agreement is a separate check on the tested books.

The predictor takes consecutive issue blocks at 0 and corresponding
intakes and issues at the neighbours. It gets no funded words.
The replay checks that each block used is a single exchange and
none were silent. On other records an ambiguous alignment would
require another witness. We score the extra issue at both ends and
check every neighbour's earlier issues including their payloads.

| Comparison | Eligible | Delayed | Different final holder | Issued to 0 | Issued outside |
| --- | ---: | ---: | ---: | ---: | ---: |
| Initial 33 | 33 | 18 | 18 | 1 | 32 |
| Fresh 33 | 32 | 19 | 16 | 3 | 29 |

Each sample covers all three levels with ordinary priority and
placement one. Fresh seeds are 7492 through 7502. Level 1 seed
7502 had just one receipt at the trigger. We excluded it here
and kept it in the [larger grant test](INPUT.md). All 11 fresh
bounded Level 202 comparisons were eligible.

On bounded seed 7497 the first receiver was 3. It kept making
the same issues. The difference shifted to 7, which paid 18 on
comparison 47. On 7494 the same first and last holders instead
gave a return to 0 on comparison 51. A permanent assignment to
the initial receiver would miss both. Comparison indices order
local events. They carry no duration in seconds.

This shows how to follow a collective change through busy traffic.
It also gives an alternative to interpreting each new location
as the motion of an object. The cyclic choice of outlets accounts
for the relocation. No electric coupling, spin, binding or mass
follows from these comparisons.

## Replay

[Eight exchanges](short.json.gz) · [Later reports](tails.json.gz) ·
[Four books](star.json.gz)

Run `python -IBS read_short.py` here with Python 3.11 or later.
With NumPy and a C compiler, run `python -IB short.py` and
`python -IB star.py` to repeat acquisition in both traversal orders.
The full runs settle and their fingerprints are compared.
