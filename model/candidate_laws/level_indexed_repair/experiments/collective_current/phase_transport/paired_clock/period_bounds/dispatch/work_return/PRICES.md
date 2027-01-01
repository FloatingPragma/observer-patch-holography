# What changed between sending and reading the reply?

**2a and 2b · Reply (0,0)** on the [eleven-unit probe](PLAN.md).
X is 32670748 and Y is 32670725. Both bought-and-refunded orders
on both bounded Level 202 mountings admit the **same flight duration
on every contact**, with variable waits before recording. This remains
possible after including the other observers’ payments.

## A missing intake

Count receipts from release. In both orders X sends issue 15 after
credit 5. Y receives it on credit 6, issues once elsewhere, and
replies on issue 7 after credit 7. X still has 11+5−15 = 1 spendable
unit at launch. Thus it must pay on its next visit. X6 arrives before
that visit and finances a second payment. Neither issue 16 nor 17
pays Y.

* With PNNW, Y7 comes from 32676866. The reply shares an intake
  starting at X7 with a payment from 32670751.
* With NNNN, Y7 comes from X’s issue 18. X needs credit 7 to pay it.
  Y must therefore miss at least one intake before Y7. The reply
  arrives alone on X8.

After issue 17 both readers could stay quiet in the two-book account.
The [complete release replay](prices.py) fixes the next outside
receipt in each order by applying ordinary service to the signed
payments and opening stocks. It finds no additional empty cycles.

## One conditional clock calculation

Try the [intake clock](../intake_clock/README.md)
`o + (p−t)G/2 + tr + k` in common units. G counts alternating
opportunities inferred from payments, r counts receipts and k counts
issues since the latest receipt. This extends the price assumption to
an overfunded opening. In particular, issues 7–12 at X span two visits
without an intervening receipt. G advances by two at issue 10, so the
step there costs 1+p−t. The service rule supplies no physical price.

| Order | X dispatch to intake start | Y receipt to reply | Difference |
|---|---:|---:|---:|
| PNNW | 2p−3 | p+1 | p−4 |
| NNNN | 3p−3 | 2p−t+1 | p−4+t |

X spans four or six steps of G and Y spans two or four. Any extra
joint silent cycle would add p−t to both spans and cancel. For the
**actual marked receipt**, add t per earlier arrival in the answering
intake. Reversing priority puts one arrival before the PNNW reply.
The corrected difference between the two orders then vanishes.

## Can a single flight fit the entire record?

Across eight releases the replay checks all 1,876 register payments at
77 addresses. It dates all operations strictly in order, using one
offset per address across releases. Both (p,t) = (8,1/3) and (9,2/3)
allow a flight of 1/6 plus a nonnegative recording wait per payment.
Collector transfers have no receiving clock.

At the first prices let z be six times Y’s offset minus six times X’s.
X’s issue 12 reaching Y4 and Y’s issue 10 reaching X11 under reversed
priority in NNNN have durations (z−11)/6 and (13−z)/6. Thus their
minimum is at most 1/6. The replay attains it at z = 12 by solving
the offset inequalities for all payments. Any shorter positive flight
fits by increasing waits.

**With p free there is no finite upper bound in this family.** Raising
p by 2c adds cG to each date. Every payment advances G by exactly one,
so the same waits now fit a flight of 1/6+c. For any c ≥ 0 local order
survives because G never decreases. This freedom is a property of the
proposed prices. An independent duration comparison would be needed
to turn the return into a physical range.

Run `python3 -IBS prices.py` here.
