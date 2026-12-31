# Which observer received the first payment?

This is a test of Level-Indexed Repair v0.1. The final law remains open.
The two examples and the nine settings used to choose the forecast were
exploratory. The following predictions were fixed before testing the other
openings. The settlement and the records stay with this law.

* **1 · Substrate.** Run each complete Level 1 sphere to settlement. Install the
  existing two monitors on B and A in a separate replay, preserving all
  physical addresses and reversing the worker traversal. Every payment word
  at every working register should agree.
* **2a · Observer measurements.** Read only A's first payer and incoming mask.
  With the fifth source at B enabled, predict the entire ordered list of A
  and B receipts by the four entries in `read.py`. Count correct predictions,
  mistakes, unknown inputs and missing A readings separately. The fifth bit
  by itself should tell whether B already had a receipt.
* **2b · Shared order.** Independently join issued and received tickets across
  all working registers. For each endpoint receipt, adding the latest peer
  count from the installed monitor to the local count should give its exact
  rank among the two readers with one spare. With two spares it should give
  the earliest compatible rank. Count any ambiguity. This concerns order only.

Use the fixed hands in `acquire.py`, stock one with one extra at register 1
and placement 537. Set the hands at 2 and 33 to all nine pairs. For each
pair, turn one further hand by one or two steps at every working site except
1, 2, 13, 33 and 50. For pairs (0,0) and (2,2) also test adding a second
spare at each such site instead of turning a hand. Count settings equally.
