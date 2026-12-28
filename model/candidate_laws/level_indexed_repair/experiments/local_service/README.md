# Local service control

**Asynchronous service control.** An asynchronous exchange
between neighbours reproduces the [frozen ordinary service](../../RULE.md).
The initial orientation of each link and each receiver’s priority remain
supplied. The experiment removes the shared sweep, simultaneous start,
calendar and stopping query. It adds private control messages. It covers
ordinary finite openings with one or more units per working register and a
path to absorption, without a mounted device or further grants.

## 1 · Exchange and proof

Each register sees its own opening and three local contacts. On each working
link the side that sends first starts with an empty predecessor in its inbox.
The other side waits. Each funded register wakes locally, possibly on an
incoming message before its own wakeup. Any pending surplus, paid input or
request for the next answer activates a visit. Gather one answer per working
neighbour. Read the paid answers in local priority order and issue up to three
payments in cyclic order. Send a paid answer immediately. Hold an unused
door’s empty answer until requested or until asking on that link. Empty
answers and requests are private coordination with no label, stamp, credit
or journal entry. A collector receives silently.

Each direction uses a reliable FIFO channel. Flush a held empty answer
before a request. If the requester’s answer is already in the recipient’s
inbox, that request concerns the recipient’s upcoming visit. Otherwise the
recipient already served the requested visit and flushes its held answer if
needed. This distinction works because answers alternate directions on an
edge. The requester has already supplied its own preceding answer, delivered
before the request by FIFO, and cannot send another answer until it hears
back. There is at most one outstanding request per missing input. An answer
already travelling needs no duplicate. No message carries a visit number.

For the proof alone rank each endpoint’s successive visits 1,3,5,… on the
initial sender and 2,4,6,… on the other. A visit of rank r takes one answer
from rank r−1 on each working link. Rank zero is the initial empty marker.
Induction gives exactly the original outgoing payments and sealed payloads.
Reading a packet later leaves the captured contents intact. Direct frames
carry both the sender’s stamp and the last peer stamp received, the first
door and its echo, and Bea returns the offered originals. For the historical
cut use Ada’s own credit through 200 when receiving, and Ada’s transmitted
stamp below 200 when Bea receives. No shared clock is queried.

Each active visit either gets the missing answer or requests strictly
earlier work. Induction on rank and eventual delivery resolves every such
request. The original finite settlement has finitely many payments. By
correspondence each active visit caused by surplus or a paid packet occurs
within that finite range or one receiving visit later. Additional requests
descend in rank, with finite branching. Empty answers alone initiate no
work. Thus the messages stop, every debit has reached its destination and
no surplus remains. Silence certifies no globally readable deadline to a
local observer. The simulator inspects quiet channels only for the audit.

## 2a and 2b · Comparison

Run `python3 -B check.py` here. The [receipt](records.json) compares oldest
and newest ready links first, with FIFO within each link. On whole Level 1
with four grants per working register all 77,492 payments agree. Ada 0/0
and Bea 3/1 confirm through local credits 577 and 579. Both traversals give
Ada’s first confirmation for pair 0,1 at credit 13. Changing receipt priority
moves it to 12. This is a change of local protocol. On the ordinary opening
77,018 working payments require 157,873 empty answers and 153,055 or 160,030
requests in these executions. The settled one-unit control issues no messages.

The [checker](check.py) runs the original solver only after local execution.
It compares every working register’s ordered tape, hands, balances, directed
payments, labels, original pages and latest marks, plus the two clock books,
first-door echoes, offers, acknowledgements and cut. The additional whole
Level 0 case uses two units per register. Control traffic would itself reveal
execution order if exposed to the observers. No argument here removes that
private channel or derives a physical time unit.
