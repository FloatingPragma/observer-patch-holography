# Can the other observers reconstruct Ada's or Bea's missing book?

**They recovered all 7,000 disputed clock intervals.** We then
tried eight fresh openings, hiding Ada and Bea in turn. The other
working observers recovered all 16 ordered contact books, including
the payment labels, byte for byte. They used their own records of
the missing observer's replies. This is a reconstruction after
settlement. The [one-reader forecast](COLD.md) asks what can be
said before a reply.

We used [level-indexed repair v0.1](../../../../../RULE.md).
The final law remains open. The result uses settlement, the
service rule and the known preparation. It identifies which
receipts belong together, leaving physical duration open.

[First plan](EXTERIOR_PLAN.md) · [Return test](RETURN_PLAN.md) ·
[Reader and replay](exterior.py) · [Evidence](exterior.json.gz)

## 1 · Substrate

Use the 64 [ordinary openings](COLD.md) and seed 109071 on each
complete level from 0 to 3 with both priorities. Use the same
placement one and four units per worker. No later grants. Match
the fingerprints of the original settlements. Repeat the fresh
ones with independent work reversed. Each pair of priorities
shares its starting directions. The two missing books in each
experiment come from a single settlement.

Keep the charts of contacts and the ordered issues and receipts
of every worker except the target. For the timing test erase
payloads, packet dates, first-door reports and direction seeds.
A station's own first payment still reveals its first door.
With the charts and preparation this gives substantial information.
In particular, someone replaying the law would need to try at
most three opening choices for the missing worker. Here we test
which comparisons between the surviving records suffice.

Split consecutive issues into threes with any short group last.
These are exactly the dispatches. Fewer than three payments
empty the available stock, so a new receipt must precede further
payment. Each intake, a run of receipts, funds a dispatch.

## 2a · What the exterior records fix

Match the nth payment on a directed contact to the nth receipt at
the other end. First omit every match involving the missing worker.
Use a separate zero for each worker's first dispatch. Test the
[constant directed difference](../../../../collective_current/flight_clocks/interval_transfer/CLOCK.md)
on the remaining matches. For a payment at dispatch i of u
received just before dispatch j of v, require

$$T_v(j)-T_u(i)=b_{uv}.$$

Every worker pays all three doors at its first dispatch. On a
contact matching the first two dispatches at both ends in order,
subtracting the equations equates the two first intervals. Such
contacts connected all the retained workers in every test. Give
the common interval value one. Each first payment reaches the
recipient's first or second dispatch, fixing each directed
difference to zero or one respectively. The two directions sum
to one on each retained link. The service rule admits this
comparison because the lanes alternate and every first dispatch
is full. Using that fact to establish consistency gives no
duration to an empty opportunity.

The equations now fix relative dates within each connected
component of **dispatches**. A circuit has to give zero net
difference. Disconnected components can still slide under the
equalities alone. All three senders reach the hidden reader in
its first intake, so the common shift for their issues cancels
when comparing arrival order. Within a component, equal dates
predict one intake and distinct dates predict ordered intakes.
Between two consecutive issues by the same sender count the
distinct dates strictly inside, then add one. Use this count
only if every unconnected issue by another sender is excluded
from the interval by that sender's own order.

## 2b · What the replies add

We can now use receipts **from** the missing worker in each
neighbour's own book. Set the date of the first incoming group
at the missing worker to zero. A reply there at date t arrives
at its recipient at t + 1 in the exterior charts, by the
reciprocal sum. If all three neighbours first hear from the
worker in their opening dispatch, it had already paid at date
−1. If all hear in their second dispatch, it first paid at zero.
We checked this distinction on the three books.

Try each possible first door. Begin with three spendable units.
At each dated arrival group add one per ticket, then spend up
to three in cyclic order. Match each payment to the next receipt
from that worker on the chosen door. This gives a date to the
receiving dispatch. If its component already has a date, check
it. Otherwise this match fixes the offset of the entire component.
Include all its newly dated inward payments in order. Reject a
conflict, a missing or surplus ticket, or a new arrival that
would have had to occur already.

**Why a component cannot surprise the reader earlier.** Follow
the first exterior dispatch of an undated component backwards in
the actual service order. An opening dispatch already has an origin.
A receipt from another exterior worker would connect that earlier
issue to this component. A dispatch using only leftover stock
would need checking separately. In all eight instances of this
last case across the tests, exterior matches already joined the
dispatch to its predecessor and put it one interval later. Thus a
still undated component must first receive from the hidden worker.
That receipt dates the component before it can return a payment.
The argument uses causal order. A zero directed difference does
not erase the order of issue and receipt. No hidden worker needed
a dispatch from leftovers alone after its first dispatch. The
reader stops if it needs that extra comparison.

For the final check restore the public opening label, receiving
priority and the marks on the neighbours' issues toward the
missing worker. Combine the marks by union and predict each
contact byte in order. Also read the peer's first door and its
credit at each direct payment from the peer's own book. Score
these fields separately. No copy of the missing worker's outbound
payload serves as an answer key. Changing those copies in the
two archived panels leaves the prediction intact. This check
covers the contact bytes and those direct reports. It does not
reconstruct every indirect page.

| Comparison | Original openings | Fresh openings |
| --- | ---: | ---: |
| Missing books | 128 | 16 |
| Issues by different neighbours compared in one component | 90,210,066 / 99,891,004 | 11,286,980 / 12,491,842 |
| Adjacent intervals determined before using replies | 42,574 / 51,542 | 5,390 / 6,442 |
| Of those where the endpoints disagreed | 4,180 / 7,000 | 566 / 884 |
| Adjacent intervals determined with replies | 51,542 / 51,542 | 6,442 / 6,442 |
| Disagreements recovered with replies | 7,000 / 7,000 | 884 / 884 |
| Correct bytes | 310,016 | 38,760 |
| Correct direct receipt dates | 51,734 | 6,466 |

There were no errors where the comparisons gave an answer.
Abstentions in the first test need not be irreducible. The
second test left one opening door and one book each time.
Totals per door alone leave all three rotations tied whenever
the total paid is divisible by three. This happened in 56
original and eight fresh books. The extra byte comparison was
retrospective on the original Levels 0 and 1. The many pairwise
comparisons reuse the same payments.

**What changed for the clock?** Applying one tick per intake at
both ends fails even on these ordinary openings. The surrounding
observers can determine exactly which *additional* intakes one
end recorded between shared events. Travel, processing and the
duration of local gaps remain to be tested with other instruments.
No physical unit, free motion or particle identification follows.

## Reproduce

Run `python -IB exterior.py` here with NumPy and the native build
dependencies. For a check without acquisition use `--read`.
The archive contains the trial, fingerprint, results with Bea
then Ada hidden, and the complete panels for ordinary priority
on fresh Levels 0 and 1. The reader names the columns in `COLUMNS`.
SHA-256 of the uncompressed JSON is
`11bfd49269db2b4432832c33df55c7a303db1e838ceed438fba10c4451b4e87d`.
