# The same two issues reach 10 in the opposite order

**2a and 2b · Bounded Level 202, seed 1486.** A single grant at 8 reverses
the arrivals at 10 of payments from 23 and 3. The two senders can each
have exactly the same signed entries through payment. Any clock that
repeats local interval ratios on these prefixes requires a change of
delivery time. One earlier report at 3 makes a fixed delivery time
possible again.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=crossed-arrivals) · [Preparations](FRESH.md) · [Signed books](fresh.json.gz) ·
[New paired reports](crossed.json.gz) · [Exact checks](crossed.py)

## Select the comparison before the grant

Use the two openings of a [FRESH pair](FRESH.md). In each arm choose the
intake order that admits the first sender ahead of the second.

| Receiver | First sender | Second sender | Grant to | Priority |
|---|---|---|---|---|
| 10 | 23 | 3 | 8 | Reversed |
| 21 | 8 | 38 | 23 | Ordinary |

On copies, register the receiver with the first sender. Find the first
unequal count that sender has heard of the receiver. Take the opening
with the **smaller** count. On fresh copies register 40 with 19. Compare
no grant with one extra unit to the indicated relay when it finishes
the intake reaching its own receipt 93.

For example, start 40 first and use doors 00100000 or 00100200 in the
order 19, 8, 21, 38, 23, 10, 3, 40. Start 19, 40, 8 and 3 occupied.
At its receipt 13, observer 23 has heard of receipt 4 or 3 at 10.
Choose 00100200. These are signed entry numbers from one.

| Sender | Two earlier payments, issue → receipt at 10 | Next issue | Ordinary arrival | With grant |
|---|---|---:|---:|---:|
| 23 | 180 → 86, 185 → 90 | 192 | 92 | 94 |
| 3 | 82 → 81, 88 → 87 | 94 | 93 | 92 |

The books agree at 10 through entry 91, at 23 through 192 and at 3
through 94. On 00100000 the arrivals also reverse, but 23 issues its
payment **one entry later** with the grant. The early reading selects
where the same-prefix comparison applies.

This works for all **190** pairs, 95 on each arm. In each, find the
first unequal signed entry of the receiver and compare the next payment
from each sender. The two preceding payments from each are the anchors.
The selector and order test are retrospective. The extra registrations
are measurements on copies.

## Which clock predictions conflict?

Call the senders A and B. On each sender's clock divide the duration
from its second anchor issue to its next issue by the duration between
its two anchor issues. Call the two ratios $r_A,r_B$. At the receiver
let $A_0,A_1$ be the two anchor arrival dates from A, with $B_0,B_1$
defined similarly. Put $a=A_1-A_0$ and $b=B_1-B_0$.

If each direction repeats its own issue-to-entry delay over just those
three payments, the next arrival from A minus the next from B, divided
by $a$, is

$$
r_A + (A_1-B_1)/a - r_B b/a.
$$

Each quantity on the right is a ratio on **one** local clock. The
clock readings may depend on the whole signed prefix. Different origins
and positive constant gains for each observer on each copy cancel. If
the ratios repeat on identical prefixes, the expression cannot go from
negative to positive. Even different constant delays on the two copies
do not help. Some delay must vary within a triple, or some local ratio
must change. A delay here includes booking.

## Two controls on every selected pair

* **Keep the three clocks through the test.** Give the receiver identical
  dates through its common prefix and each sender identical dates through
  its payment. One extra delay on A's final payment in the grant copy
  suffices. Every other transfer on the two complete histories takes one
  example unit. In the table that one delivery takes four.
* **Keep all delivery times equal.** Register B with the grant recipient
  instead. In every selected pair, B's first differing report is on
  the very entry before B pays. It is **one lower** with the grant.
  It comes directly from the funded relay, on a payment issued after
  the grant cut. Thus the grant has a recorded path to B’s issue, and B
  can distinguish the copies using the new registration. In the example,
  3's entry 93 hears 96 or 95 from 8. Allow B's clock
  to respond from this receipt onward. All transfers on both histories
  can take one unit. All eight observers retain equal dates across
  copies until a difference in signed entry, funding or that report.
  With the other ratios held fixed, $r_B$ must decrease.

For each pair the checker constructs both sets of dates by equating the
specified prefixes and propagating lower bounds from adjacent entries.
It then checks every payment, all local orders and the prefix equalities
on both full histories. These are separate feasibility examples per
pair. No independent duration or universal clock formula has been
established. The second control matters because a broader local record
can distinguish preparations before the payment whose timing is at issue.

Run `python3 -IBS crossed.py`. With model dependencies add
`--native` and omit `-S` to regenerate the new reports in both
traversals. All eight signed books are compared with the originals.
