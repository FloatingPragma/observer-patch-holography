# What the ticket intervals determine

On the [tested Level 0 openings](README.md), a clock that repeats
the same response to the same local passage has **one return unit
and a separate offset for each directed contact**. Two tickets on
the same contact cancel its offset. Different payers in their
receiving intakes do not spoil that cancellation. The final law and
a calibration to physical proper time remain open.

## 1 · What is assumed

Assign a date to each individual payment, matched in two books.
A receipt at h from p belongs to an intake with payer set S. For each
immediate issue by h to k, suppose the date difference from that receipt
is a positive number

\[
 D(p,h,S,k).
\]

This permits a separate response for every input contact, intermediate
station, set of incoming payers there and exit. It includes handling
and transmission. At an issue the station can already know S. It cannot
read which other stations will pay k in the same intake. The assumption
excludes dependence on those other payments, earlier history, the
position of the ready door, payload, supply and receipt priority at
fixed arguments. The last exclusions are substantive. The repair
specifies order and counts. It supplies no duration table.

For example, one can date each payment at issue and include its
subsequent trip in the next passage. A fixed lag on each directed
contact changes this convention to delivery by adding the difference
of the two lags. Either convention gives the same intervals on one
contact. Dates may tie at this resolution even when the book gives
a priority order. No timing equality between distinct receipts in one
intake is needed in the inference.

## 2a · The calibration and its last equation

Use each working payment as a vertex. Draw a directed edge for every
passage. At h the first three issues after the intake, or all if
fewer, are immediate. Issuing fewer spends all available surplus,
and h never spends its last unit. This proves the rule from [the
service](../../../../../../SPEC.md) on the stated openings. Keep
initial issues as tickets but give them no predecessor at h.

Along a path, add D when walking forward and subtract D in reverse.
The sum around every circuit must vanish. The [checker](tickets.py)
compares both copies of each ticket and its five bits. It walks a
spanning forest, retaining the parity of the passage counts along
each path. Every additional edge closes a circuit. Its row is the
signed count of each passage type. Elimination modulo two certifies a
lower bound on real rank because an odd minor is nonzero over the reals.

For a station with m working neighbours, there are
\(m^2 2^{m-1}\) types. There are 32 stations with three neighbours
and six with two. This gives 1,200 columns on 108 directed contacts.
Every circuit admits

\[
 D(p,h,S,k) = \lambda + \phi(h,k) - \phi(p,h).
\]

The offsets telescope. To check the constant term, sum signed steps
in the actual book graph. Each circuit has sum zero. For a proof on
other openings with the same service, two successive issues linked
by a passage are exactly one half-service apart. Thus a closed walk
has as many forward as backward steps. This argument proves a
combinatorial identity. The clock reads no scheduler values.

The graph of contact types is connected. The checker verifies this
with every allowed transition. Differences of offsets have dimension
107. Following a contact by its reverse and back gives a sum of
\(2\lambda\), so the constant adds one dimension. This gives the
upper bound \(1200-108=1092\) on rank. Positivity requires
\(\lambda>0\).

| Books added to the 160 ordinary openings | Certified rank |
|---|---:|
| None | 1,091 |
| Return through 24 | 1,092 |
| Same comparison with 24 turned away, in place of that return | 1,091 |

In the first sample, the passage from 33 into 24 alone and back
occurs 72 times. Give just this column value one and all others zero.
The signed circuit sums vanish even over the integers. This vector
is outside the displayed family because changing the payer set at 24
changes the value for the same two contacts. The same vector survives
the control. This proves both lower ranks exactly for the circuit
equations.

In the added experiment, 33 receives from 20, pays 20 and 24, gets
both replies and pays 20 again. The same starting ticket and ending
ticket have these two paths, with the superscript denoting the ordinal.

\[
 (20,33)^1 \to (33,20)^1 \to (20,33)^2 \to (33,20)^2,
 \qquad
 (20,33)^1 \to (33,24)^1 \to (24,33)^1 \to (33,20)^2.
\]

Only the second path uses the extra column. Equating the two sums
eliminates the remaining freedom. Turning 24 toward 27 breaks that
comparison. Together with the rank bound this proves the formula for
all 1,200 responses. The full-sphere calibration is shared. Each
subsequent listener uses only its own group and the offered ordinals.

## 2b · From the table to a reading

If two connected tickets share a directed contact, each admissible
date assignment gives their separation as the signed path length
times \(\lambda\). This length is even because successive payers
alternate lanes. A reciprocal return has duration \(2\lambda\).
The ratio is therefore half the signed length. Refuse disconnected
pairs. For two immediate issues from the same intake at 0, subtract
their passages from a common incoming ticket. The difference is
just the difference of the two exit offsets. This cancels across
paired releases and proves the common interval.

On the [earlier records](../README.md), 34 pairs of listeners and
preparations lacked two paired releases. Of 17,262 comparisons, two
private groups could read 16,156 and agreed every time. Only one
could read 480. Neither could read 626. This is a retrospective
calculation on the previous records. The [separate instrument](README.md)
uses new settlements.

On seed 31001, stock two, ordinary priority, the payments to 3
are numbers 2 and 3 from 0. Those to 5 are numbers 1 and 2. At 3,
follow the next two exchanges with 6, then the issue to 12. Step
back from that issue to the second endpoint. Five steps forward
and one back give **two returns**. The private chain at 5 uses 16
and 19 and gives the same result.

## Where the result stops

Permit an additional delay at receipt depending on k's other
payers. With unit passages, delay completion by half a unit at 3
only on intakes with payers 0 and 6. The intervention on dates is
an endpoint difference. It preserves positivity, every circuit and
the local order. For example, put issue dates at integral steps for
this witness and normally register delivery a quarter step later.
The shifted delivery still precedes the next issue. On the above
pair the first intake has 0 and 12, the second has 0 and 6. The
completion interval becomes 2¼ returns, while 5 still reads two.
This is the [original ambiguity](../README.md) at a different event.
The earlier result stands.

Even with the contact hypothesis, a unit passage can consist of
one quarter flight and three quarters handling, or three quarters
flight and one quarter handling. Both give the same total at every
step. Counting the shared releases distinguishes a wait between
emissions. It leaves the division of each passage into travel and
local handling open. A separate comparison at departure and arrival
with known response times would test that division. Even for
reciprocal flights with one handling time per station, [37 independent
changes of flight time](FLIGHT.md) leave all the records intact.
