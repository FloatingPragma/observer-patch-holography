# How far do observers need to compare?

**Eight working contacts suffice and seven can fail** for the
launch sign on the three prepared [return guides](RELAY.md).
Give D the positive donor's clock and let the other observers
compare payment words. Both the clock placement and the calibrated
meter are held fixed. This is a finite result for level-indexed
repair v0.1. The final law remains open.

## 2a · Where two forecasts failed

Keep the first two entries at D as the test for a meeting.
Require receipts from P and Q, in either order. The
[first comparison](PREFIX_PLAN.md) adds two local questions to
the credit rule. It fits the 580 simultaneous meetings. When
we held the second grant back for the first new issue, it missed
42 of 1,146 meetings. Six negative launches gave credit 3, the
earlier positive answer. A payment from the side can reach the
positive donor before it issues.

The [revised comparison](GAPS_PLAN.md) also asks X about its
opening entries. It fits both earlier sets and misses **1,464**
of the remaining 10,548 meetings. The table keeps each rule's
first test on fresh data separate. The counts cover deterministic
settings, including replicated placements and both priorities.

| Second grant | Releases | Meetings | First test on those records | Wrong |
| --- | ---: | ---: | --- | ---: |
| Alongside the first | 23,692 | 580 | D's second credit alone after the meeting check | 86 |
| After one payment | 46,636 | 1,146 | First comparison | 42 |
| After two or more payments | 446,180 | 10,548 | Revised comparison | 1,464 |

## 2b · An exact ambiguity through seven contacts

Use the first mounting. Count payments from the first grant only
to specify the second grant. No observer uses that count to decide.

| First grant | Subsequent payments before funding P | Total price |
| --- | ---: | ---: |
| Negative donor 32674410 | 15 | +1 |
| Junction J = 32674415 | 10 | −1 |

P = 32676930 costs −1. The donor costs −1 and J costs zero.
On the first release J hears the negative donor and pays it back.
The donor pays each outer neighbour and hears back before paying
J again. On the second release J pays the donor straight away and
gets an immediate return. Those five extra payments on the first
release explain the different waits. Both programmes then visit
the positive donor once.

D hears credit 1 on receipt two for both signs. The two designated
credit series agree through clearance. So do **all** payment words
within seven contacts, both in the [directed prefixes](BALANCE.md)
of the meeting and through clearance. The same comparison holds
under both preparations and priorities at each mounting, twelve
opposite pairs in all. J is eight working contacts away. Its first
entry is a receipt on the first release and an issue on the second.

Thus even a joint rule on those seven-contact payment words and
the two credit series cannot be correct in both cases. This lower
bound excludes neither another clock placement nor an active probe.
It uses no restriction on the complexity of the decision.

## 2b · A sufficient comparison

The [count argument](BALANCE.md) recovers the price on all 12,274
meetings. After disclosing which preparation filled B, it also
recovers both funding sites, counting repeats. It needs no
information about the delay.

A shorter reading found **after** acquisition works on exactly
these finite settings. Start at D's two receipts. Request the same
prefixes, ending a branch whenever the next payer would be more
than five working contacts from D. As before, sum the price times
issues minus receipts away from D. Then use D's second credit.

* At zero, keep the sum.
* At 3, ask the positive donor for its first entry. Add one if
  it issued first.
* At 1, ask J for its first entry. Subtract one if J heard the
  negative donor first.

Reduce the result modulo three. Every requested entry already
belongs to the meeting's directed history. The reader obtains the
same result when given the complete books and when given only
those histories. The positive donor is within seven contacts.
J is at eight. The shorter reading is verified by enumeration on
these guides. The wider count argument applies to other guides
under its stated hypotheses.

## 1 · Why the delay list ends

Both ways of filling B leave exactly one resident at every installed
station. Each grant adds one payable unit. Until the second grant
there is one moving task. It pays on each successive service after
its first issue. No new meeting is possible after it fills a vacancy
or reaches a collector. One task alone can no longer produce two
receipts before D pays. If it reaches D first, D pays on the next
service before another payment can reach it. This ends the search
for later grants.

A grant between an idle initial even service and the first odd
issue gives no further payment order. When the second grant goes
to an odd station it has the simultaneous order. When it goes to
an even station it cannot issue until after that first odd payment.
It has the one-payment order, including when it funds that payment's
recipient. Private grant stamps can differ. The readers ignore them.

The [native runs](windows.py) retain each later meeting and its
full payment books on collars of widths four and seven. The
[separate enumeration](timing.py) follows the two available jobs
by the cyclic doors, stopping at first absorption or first arrival
at D. It checks every accepted triple of first site, gap and second
site in order, then replays the full exchanges and both credit series.
It counts rejected settings without storing their later histories.

Run `python -IBS relay_check.py` and `python -IBS timing.py` here.
With the native dependencies run `python -IB relay.py --survey`,
`python -IB relay.py --staggered` and `python -IB windows.py`.
The [simultaneous](unfixed.json.gz), [one-payment](staggered.json.gz)
and [later](windows.json.gz) books keep those tests separate.
