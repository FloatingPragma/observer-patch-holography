# The signal can arrive five returns before the newly funded payment

**Station 0 receives the mark from 6 on the first payment from 3.**
The issue at 3 that first became affordable when this mark arrived
can reach 0 five reference increments later. A stored mark can also
reach that same later ticket when **0 and its neighbours supplied
the return traffic** and 6 had no starting surplus.

This is a measurement on complete Level 0 of level-indexed repair
v0.1. It separates a waiting contribution from the first transmission.
The [handling and flight of an immediate response](../collective_current/flight_clocks/contact_clocks/widths/wire/FLIGHT.md)
remain combined. Physical proper time, a particle identity, rest
energy and the final law remain open.

## 1 · A prediction from one incoming receipt

Let the opening stock be s. At credit r the station has already
issued D payments, including losses to collectors. On ordinary
service with no further grants, the new receipt makes issue

\[
 n=s+r-1
\]

affordable for the first time, except when n is zero and the receipt
just fills a vacancy. The first n issues are now guaranteed before
settlement. No later input can remove funding. There are \(n-D\)
positions through the named issue. While more than three remain,
the station must pay three on its next turn. Later receipts fund
only higher positions. Thus the number of **whole additional turns**
before the turn paying n is

\[
 q=\left\lfloor(n-D-1)/3\right\rfloor .
\]

The ready door at opening plus \(n-1\) modulo three gives the exit.
For a working door its directed ticket number is
\(1+\lfloor(n-1)/3\rfloor\). These predictions need only the local
prefix ending at the receipt. [Lean](SettlementAccounts.lean) checks uniqueness
of the count under this service recurrence. This is a threshold of
the payment budget. The law never assigns a named unit to the issue.

## 2a · What the recipient can time

For a working exit the first payment on that door after the intake
is immediate. If q is positive, each intervening full turn includes
that door once. Thus the first and last tickets on that contact are
q ordinals apart **with no missed turn**. This last condition is
essential. Unrelated consecutive tickets can be arbitrarily far
apart in a larger preparation.

Use the [previous calibration](../collective_current/flight_clocks/contact_clocks/widths/wire/PROOF.md)
with no refit. At the recipient compare the two tickets using only
paths through its private seven stations. The repeated passage
hypothesis gives the interval in returns when the tickets are
connected. For the proof, a path's signed length equals the difference
of the two issue stages. The q consecutive turns give length \(2q\).
No stage numbers enter the calculation.

On the [48 ordinary openings](private.json.gz) all 167,536 newly
funded issues matched their predicted exit and turn. Of these 5,764
went to collectors. For tickets from 0, the private clocks at 3, 5
and 11 saw 2,670 intervals of one return. They could not connect
12 further pairs. Another 2,698 have q zero and compare a ticket to
itself. These are not timing tests. Replacing the first endpoint by
its predecessor changed all 4,524 linked comparisons where that
control was possible. [Settings](PLAN.md) · [Reader](waiting.py)

## 2b · What the two different launches predict

Open with one resident each, nineteen units at 5, two at 6 and
\(1+3d\) at 3. Aim 6 at 3, 3 at 0 and 0 at 3. Move the fifth source
mark to 6. Station 6 pays 3 first. Its mark goes out on every
subsequent issue at 3. At 3 the first receipt makes issue \(3d+1\)
affordable. Its exit is 0, its ticket ordinal is \(d+1\), and its
extra wait is d full turns. Station 5 funds one reference payment
per turn through the sixth intake at 0. Read the number from 5
through the intake of each arrival from 3.

| d | First mark at 0, in reference counts | Newly funded ticket at 0, in reference counts |
|---:|---:|---:|
| 0 | 1 | 1 |
| 1 | 1 | 2 |
| 2 | 1 | 3 |
| 3 | 1 | 4 |
| 4 | 1 | 5 |
| 5 | 1 | 6 |

The [72 settlements](marks.json.gz) include four runs per row with
the mark, four with the bit muted and four with the opening surplus
at 6 withheld. Muting preserves every payment slot and removes the
bit. Withholding the unit leaves the bit at 6.

For positive d, 3 can already pay all three doors at its first
opportunity. This includes a payment to 6. In the withheld arm
that payment funds 6's reply to 3. The second payment from 3 to 0
then carries the mark. On all 20 positive-d pairs, ticket \(d+1\)
has **the same entire five-bit payload, local credit at 0 and
reference count from 5** as in the early launch. The first payment
distinguishes all 20. For d zero, 0's payment to 3 funds its first
response in the withheld arm. It arrives one reference count later
and lacks the bit. The bit still reaches the second payment.

The comparison uses the [ordinary books](README.md#replay). It
rules out identifying the original launch by that one late deposit,
even with both clocks. It leaves the earlier measured difference
intact. An identification based on material transport must exclude
this replacement mechanism on the same records.
