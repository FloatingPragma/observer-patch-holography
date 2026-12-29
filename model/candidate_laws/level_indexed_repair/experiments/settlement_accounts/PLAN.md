# Which comparison ends exactly at settlement?

Use level-indexed repair v0.1. The final law and the physical clock
are open. Check the [ordinary service](../../RULE.md) with no new
grants after the opening. The theorem concerns cuts after each
completed transfer or whole batch with its deliveries. A receipt can
settle a local account even while other stations remain active.

## 1 · Compare the payer's budget to the neighbours' receipts

At each station keep one unit if possible. Count all receipts and
subtract booked collector payments from the available surplus.
Apportion this budget in the cyclic order of the working doors,
starting at the opening hand and skipping collector doors. This is
a budget that can fall when the collector is paid. It makes no
promise of a future delivery. The payer sees no outgoing working
tickets for this calculation. Each neighbour counts only its own
receipts from that payer.

Test whether every difference is nonnegative, the sum equals the
total unspent surplus and exact agreement on all these contacts
is equivalent to no further legal payment. Require at least one
working neighbour per station. Check all cuts of the ordinary
Level 0 opening and whole Level 1, plus mixed vacancies, reversed
priority and a collector-only last move. Check the full baseline
order against reverse traversal and the scalar rule. Include the
bounded Level 202 contact graph in the domain check. No running or
terminal kernel flag enters either reader.

## 2a · Predict the delay from the incoming book

For any receipt that first makes debit n affordable, freeze the
number of issues already written. Predict how many full turns the
station must pay before the turn that pays n, and which neighbour
will see that issue. Test against the orders reconstructed from the
whole books. Separately test the waiting time on fresh Level 0 paid
paths by the private [contact clock](../collective_current/flight_clocks/contact_clocks/widths/wire/README.md)
at the recipient. Exclude the payer from this clock. Keep all
disconnections and exits to collectors separate.

## 2b · Compare an ordinary signal and its payment

Let 6 send one fresh mark to 3. Give 3 one unit plus d complete
turns of advance funding, d from zero to five. Aim it first at 0.
Give 5 enough for six reference payments to 0. No one else funds
3 before its first issue. Predict the first mark on the first
3 to 0 payment at every setting. Predict the additional issue made
affordable by the first receipt at 3 on the (d + 1)st 3 to 0
payment. Demand exactly d reference increments between their
intakes at 0. Repeat for seeds 61191 and 61209 and both receipt
priorities. Mute the source mark and withhold the source unit
separately. Check for replacement funding. Identifying the first
newly affordable ticket does not identify a moving object.

For the private comparison, use complete Level 0 with placement 1,
seeds 61220 through 61227, stock 2, 4 and 7, and both priorities.
Predict the interval at 3, 5 and 11 for every issue from 0 funded
by a new receipt, including the zero intervals. Replace the first
endpoint by the previous ticket when present as a control.
