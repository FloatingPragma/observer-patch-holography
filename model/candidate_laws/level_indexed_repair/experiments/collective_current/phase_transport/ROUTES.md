# Which shared departures can repeat?

The limit on [two or three coincident changes](LIFT.md)
extends to **arbitrarily many changes**. On the repeating
two-stripe preparations, any finite signed group eventually
travels without joint dispatch. Changing to four stripes
allows a [stationary pair](PROBE.md) with repeated joint
dispatch. A moving pattern with an exact nonzero translation
period still cannot have such a meeting on either family.
[Six stripes](MOVING.md) allow it.

This is a calculation on [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. Use the regular chart, no
reserves and the finite signed count of the [contact
test](LIFT.md). The calculation covers the ideal interior.
Apply it to finite preparations only while that interior
contains the required contacts.

## 1 · Single routes

Assign either one or two payments to each stripe on the
first even visit. Choose all first directions. The incoming
sets determine the first odd counts. Require those to be
one or two too. Keep the choices where the first odd
payments supply the complements of the initial even counts.
Then every second departure uses the remaining doors and
the opening repeats every four transfers. The two-stripe
test includes both orders of the stripes.

Choose a sign. Follow one count through the first available
door of that sign. Call this the first route. Its next
stripe and step depend only on phase modulo four and
stripe. A cycle of these pairs has length 4, 8, 12 or 16
because there are four phases and at most four stripes.
Call positions on such a cycle recurrent. These are
positions in the graph of phase and stripe, even when
their contact addresses keep changing.

On the infinite chart the first route maps the recurrent
positions bijectively to the next recurrent positions.
Indeed the previous phase and stripe on the cycle are
unique, and the step on that stripe is a fixed translation.
Every first route reaches a cycle within 16 steps.

Construct a second route. At recurrent positions take
the next door in signed order, everywhere else take the
first. Record the displacement of each recurring route
over 48 transfers, a common multiple of the cycle lengths.
These are displacements in the contact chart. No clock
rate or physical speed is assumed.

| Stripe count | Preparations with sign | No common displacement | Only zero in common |
| --- | ---: | ---: | ---: |
| 2 | 128 | 128 | 0 |
| 4 | 2,496 | 768 | 1,728 |

The [finite check](routes.py) enumerates all choices and
follows every starting stripe at phase zero until the first
repeated phase and stripe. Every cycle visits phase zero.
On two stripes all first routes at a given preparation and
sign have the same displacement.

## 1 · Many counts

At each occupied recurrent position reserve the first
count for the first route. When opposite signs do not
cancel, the number of such occupied positions cannot
decrease. Each sends at least one through its first door,
and the destinations are distinct by the bijection.

After the last cancellation treat each sign separately.
There are only finitely many cancellations since each
consumes two counts. With finitely many counts the number
of occupied recurrent positions eventually stops growing.
From then on their set follows the first route exactly.

Suppose a count remains beyond the reserved ones.
Follow one possible succession of extra counts. Away
from recurrent positions its first door is available.
At an occupied recurrent position the second door is
available since the first is reserved. At the destination
the arriving extra remains extra. If that destination
is recurrent, it already receives its reserved count,
since otherwise the number of occupied recurrent
positions would have grown. This proves that the second
route can continue. Its visits to recurrent positions
cannot stop, since elsewhere it follows the first route.

On two stripes the finite occupied recurrent set shifts
by the same displacement every 48 transfers. The extra
route eventually shifts by a different displacement.
At a fixed recurrent phase and stripe of the extra route
that visits the occupied set, its position relative to
the translating set would walk off to infinity. This
contradicts membership in a finite set. Every remaining
count must therefore be alone on a recurrent position.

Now suppose the entire signed pattern has an exact
translation period on either family, preserving the
background phase and stripes. The absolute count cannot
drop, so no opposite signs cancel. The occupied recurrent
sets already have constant size. Take a common multiple
of the translation period and 48 beyond any transient
of an extra route. A first route starting at an occupied
recurrent position must share the pattern's drift, by
the same finite-set argument. Any extra route must
share it too, since it keeps visiting those positions.
The table excludes any common nonzero drift. A pattern
that repeats in translation therefore cannot sustain a
shared departure.

The result concerns this mode of interaction in the
signed count. Motions that leave a trail, other forms
of coupling in the books, other preparations and
additional working reserves remain open.
