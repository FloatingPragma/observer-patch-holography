# Where did Ada record a payment?

Hide Ada’s receipts and all stamps from Ada. Keep her first outgoing door,
the three neighbours’ payment words, their contacts and the receiving
priorities. Use the [ordinary service rule](../../../service.c) with four
opening units. The test concerns Ada’s receipt numbers.

## Why the search includes every actual receipt

Each neighbour groups its receipts with the issues that follow them.
Any positive intake forces payment. Pay the balance above one, up to three.
Split longer issue runs by this rule, including forced visits without intake.
Silence is possible only with one unit and no arrivals.

Ada’s opening three issues leave one unit. Each intake of k payments then
forces exactly k cyclic issues. Thus three positions in the neighbours’
books and the number Ada owes determine whom she pays next. Every addressed
neighbour must advance one group containing that arrival. Other neighbours
can advance a group without Ada or stay silent when allowed. Read their
payments back in Ada’s priority order. A common silence changes no record.
Until the first short intake, every neighbour must advance.

[The search](boundary.py) tries every such move. Induction includes the
actual history. Other arrivals are free inputs, so alternatives can include
orders the wider network would exclude. A singleton is sufficient. For the
first eligible payment on each contact, retain a candidate only if no other
contact has already reached its first eligible payment. Its rank is one plus
the total previous payments to Ada.

## What can be used when

* **Prefix** uses groups through the candidate intake, including co-deliveries.
* **Next dispatch** also checks the next arrivals from Ada at the addressed
  neighbours. **Completed** requires compatible endings of all three books.
  Both use evidence after the candidate receipt.
* Optional [passive loggers](sensor.py) copy a different reporter’s
  transmitted stamp on each payment in matched runs. Each recipient keeps the
  maximum seen, while the author records its own credit. Ada must therefore
  return the maximum sent to her so far. Check its merger at each addressed
  neighbour. These detailed histories need extra logging. The unmarked
  prediction uses none of them.

For example, on seed 1477 with ordinary priorities, neighbour 513’s 900th
payment to Ada could occupy receipt 2691 or 2692. Even all three reporters
through that intake allow both. So do the unmarked words through Ada’s next
dispatch. But at 513’s receipt 2698 from Ada, the latest Bea mark rises
from 2679 to 2682. In the earlier ordering compatible with the next
dispatch, Ada would still lack Bea’s 895th payment and return only 2679.
Checking this next dispatch with Bea’s
marks leaves **2692**, as do the complete unmarked words.

These are tests with a withheld book. No service counter supplies a duration.
