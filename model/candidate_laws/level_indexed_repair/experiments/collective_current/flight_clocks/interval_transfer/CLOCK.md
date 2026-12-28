# Which claims depend on the clock?

The [comparison](README.md) predicts an order of actual payments.
The ordinary rule implies that order whenever all the admitted
assignments agree. Interpreting a difference of two dates in this
comparison as proper time would require further evidence.

## 2a · Calibrate on ordinary receipts

In the [reference rule](../../../../RULE.md), a working station
keeps one unit and pays up to three units at its next opportunity.
Its three possible payers all work on the other lane. An intake
contains at most three receipts. Each makes a unit available, so
the first q payments after an intake of size q go out on that
first opportunity. They precede any further intake. This remains
true in the presence of the additional grants used here. On the
initial settlement, with no later grants, even a run of more than
q consecutive payments has its first three or fewer payments in
the first opportunity. Once a visit pays fewer than three, further
payment needs a receipt.

Use only matched tickets and the order in each station's book.
Let $T_i(n)$ be a strictly increasing date at the end of intake
$n$ of station $i$. Use a separate origin $T_i(1)=0$ for each
station in the calibration. The assumption under test is a constant
directed difference for the comparisons above. If an immediate issue after
intake $n$ at $i$ reaches $j$ in intake $m$, write

$$T_j(m)-T_i(n)=b_{ij}.$$

A contact matching 1 with 1 and 2 with 2 equates the two stations'
first intervals. The component containing observer 0 has 6,416
stations. Normalize that common first interval to one. Each matched
equation with only one unknown fixes it. Repeating this step fixes
19,248 local dates and 18,808 directed differences. These are
consequences within the constant difference model. The first three
intakes are taken from the initial settlement before the laboratory
releases.

Check each measured reciprocal sum against one. On the reciprocal
component of 0, assign $p_0=0$ and require $p_j-p_i=2b_{ij}-1$.
Reaching a station twice checks the circuit sum. The surviving
component contains 6,396 stations and 18,788 directed comparisons.
Changing coordinates to $s_i(n)=2T_i(n)-p_i$ gives a unit difference
on each of them. The 36 earlier flights use only calibrated links
for their immediate comparisons. The [reader](comparison.py)
checks all these statements.

The transformed dates compare intakes. One unit represents one
immediate transfer in this description. A signal travelling out
and straight back takes two. The change of origins does not
synchronize physical clocks.

## 2b · Compare an unfinished clock with the other books

On the continuation each matched immediate payment on an admitted
contact gives $s_v-s_u=1$ between its two intake marks. Inside a
connected component this determines all relative dates by signed
addition. Check every additional edge for agreement. Write each
date as $s_u=t_u+c_I$ with $t_u$ fixed and $c_I$ the remaining
free origin for component $I$.

Strict local intake order and precedence through the other payments
give inequalities. For $s_u<s_v$, with $v$ in component $J$, retain
$c_J-c_I>t_u-t_v$. Sum along paths and take the strongest lower
bound. A nonnegative cycle contradicts strict order. Conversely, if
all cycles are negative, adding a sufficiently small positive amount
to every bound leaves all simple cycles negative. Longest paths
from a common auxiliary source then give feasible origins. This
also proves sharpness. An interior difference between the two
path bounds can be imposed by two opposite weak inequalities.
Every cycle using one of these and an original edge has negative
weight. The two opposite weak edges alone sum to zero. The same
small increase on the strict edges gives a solution. Thus dates
in separate components have open endpoints. An absent path gives
no bound in that direction.

In the held test the missing station's post-cut book contributes
no event. For two immediate issues on calibrated links to that
station, adding one to both sending dates preserves their difference.
If the sign is fixed, it predicts order or a common intake. The
[order control](predict.py) instead follows local succession and
matched tickets to test precedence of the two issues.

### What the exits add

The missing station has no grant or initial excess in this window
and all three doors have working neighbours. Every incoming ticket
pays for one outgoing ticket in the count. The neighbours provide
all those exit receipts. The first paid door in the calibration
and the issue counts at the cut determine their order by cyclic
service.

Try every inward order. Pair its entries to exits by rank. All
q arrivals in one intake are equivalent for this pairing since
the next q issues are immediate. The receiver of the exit must
have date exactly two units after the corresponding sender's
intake. Require nondecreasing exit dates. A repeated payer or
a reversal of priority forces separate intakes. Require at least
two units between distinct intakes at one station and at least one
from an earlier intake through any later issue to its payee.

These are weak inequalities. A positive cycle excludes a branch.
Without a positive cycle the longest path construction gives a
solution. [The search](replies.py) discards a branch as soon as its
partial constraints conflict. It takes the union of possible signs
over the surviving branches. The constraints need only contain the
actual execution. They may also admit histories the law never runs.

### Why this predicts a receipt without assuming proper time

There is a witness assignment for every execution on this domain.
For the proof only, index successive committed half-visits of the
ordinary service. Assign to each intake the index of its delivery.
Receipts on one visit cannot split into two intakes. A nonempty
intake forces payment on the next visit of that station, so
different visits with receipts cannot merge. Immediate payments
therefore join dates one apart. The same station's separate intakes
are at least two apart. This proves all the search constraints on
the actual assignment. It also explains why the surviving
assignments can imply a receipt order without independently demonstrating
a physical clock. The reader never gets these indices.

For the additional cut comparison, the last payment into 49 has
just committed. The other lane acts next. Station 49 must send
(49, 1, 605) to 74 on that opportunity, so no post-cut intake
can come earlier. This bound uses the supplied starting cut.

## The missing two transfers

Keep the reference grant at 72's entry 3483 or 3486. Release at
51 after the first post-cut receipt at 201 in one preparation and
at 207 in the other. The [native replay](twins.py) compares
all paid words, the grant positions, payloads, pages and reported
clock marks. All agree. The two readers' expanded books at 0 and
5 agree too. The laboratory's choice of trigger lies outside
these books.

Write $a,b,c$ for the three intakes at 72 carrying tickets
(51, 2, 582), (51, 2, 583) and (51, 2, 584). From the shared
records the comparison gives

$$b-a=30,\qquad 142<c-b<148.$$

Here the letters denote dates in half returns. The first post-cut
receipts at 201 and 207 have dates $u$ and $v$. The measured
chains give $c-u=177$ and $c-v=175$. Indeed, (201, 2, 608)
goes to 248 and (248, 2, 606) continues to 207. With the trigger
known, the funded issue from 51 follows that receipt at the next
opportunity. Hence $a=u+1$ or $a=v+1$. Subtraction gives
$c-b=146$ or $144$. Both are realized. They exhaust the even
integers in the interval, as required for the separation of two
receipts at the same station in service order. Counting half-visits
in a separate implementation check confirms both. The readings
alone do not select one.

This obstruction applies to every deterministic addition to memory
that keeps the payments fixed and reads only the same ordered local
inputs. Match the openings, local grant positions and tickets. Order
the joint event graph by local succession and send before receipt.
Induct along it. Each event gets the same earlier memory, local
input and messages from matched earlier sends. Its updated memory
and messages therefore agree. An extra bit computed from those
inputs cannot reveal which trigger fired. This argument allows
arbitrary local memory. It excludes access to the controller's
choice, silent visits or another instrument.

That differs from hiding 34. In the [one-bit test](README.md#what-information-is-missing)
34 actually sees a different payer. Information exists there to
transmit. Here a physical clock must give the same reading on the
two identical records or take an additional measured input.
