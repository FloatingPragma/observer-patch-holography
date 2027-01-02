# When can 18 predict the next receipt at 7?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202, seed 1477.**
Observer 18 receives a payment from 7 carrying the number **112**.
Its next issue goes straight back. On a cleared, single-unit release,
7 will record the reply at **113**. With other payments allowed, the
same reply can reach 7 at **113, 114 or 115**. The report it carries
is **73** throughout. These are readings on the two observers’ own books.

[Plan](PLAN.md) · [All reports](reports.json.gz) · [Competing payments](competing.json.gz)
· [Exact checks](read.py) · [Earlier counterexample](../peer/README.md)

## Can other observers predict the direct report?

Start with the [three openings](../CURVATURE.md) and 302 alternating
pairs at 7 and 20. Also use the two short releases on copies of B with
opposite receipt orders. Keep the ordinary payments, funding, local
ports and directed ticket numbers fixed within each preparation. The
instrument registers one pair of readers per copy. Both traversal orders
give identical books. These are matched copies. No single observer has
all eleven registrations at once.

At receipt $j$ of $u$, let $R_{uv}(j)$ be the latest receipt of $v$
in its ticket past, or zero if none. Set $R_{uv}(0)=0$. Withhold the
two series between 7 and 18. Reconstruct $R_{18,7}(j)$ in order.

* On a payment from 7 read 7’s credit at the matching issue. Match
  by direction and ordinal.
* Otherwise the payer $u$ is 9 or 35. Read $k=R_{18,u}(j)$. For each
  other neighbour $v$ of the payer, take $R_{v,7}(R_{u,v}(k))$.
  Use 2 and 20 at 9, or 52 and 56 at 35.
* Keep the largest of the new readings and the previous high at 18.

**Why this is exact.** A direct arrival reports its sender’s credit
at dispatch, checked against every incoming ticket at 18. An issue
adds no new receipt to its sender’s past. The last receipt at each
neighbour known to the payer includes all earlier ones on that book.
Every path bringing a record of 7 to the payer comes through one of
these neighbours. A path through 18 can only bring back something
already known there. Taking the maximum therefore includes every
possible new receipt of 7 and each candidate has an actual path.
A single chosen intermediary need not see the newest record.

All **2,920** withheld readings agreed, including **248** increases
via 9 or 35. Leaving out 2, 20, 52 or 56 separately caused 64, 3,
57 or 9 misses respectively. The trial orders were known in advance.
This checks a prediction of one registration from others on those same
paths. Repeated prefixes count again, including the two A runs with
identical books at 7 and 18.

In the [opposite-order trials](../peer/README.md), 18 could distinguish
the two preparations earlier by registering 9. It reads 32 or 33 at
receipt 56, before either disputed receipt. This distinguishes these
two alternatives given their preparation. It gives no general rule for
a later choice of grants.

## What a sender can predict before a return

Now use just the reversing reader’s own registered book and withhold
the other reader’s next entry. During a serial release a single unit
moves on previously settled books. An occupied recipient can issue
next. The previous issue reveals the next cyclic port. If receipt $n$
from the peer reports $k$ and that port points back to the peer, the
unit returns before any other payment. The peer’s receipt $k+1$ will
be from this reader and report $n$.

| After the opening | Reversals | Correct next sender and report |
|---|---:|---:|
| 7 replies to 18 | 128 | 128 |
| 18 replies to 7 | 191 | 191 |

On 1,626 direct arrivals with a different next port, making the same
guess missed the sender or report 1,588 times. The report alone failed
1,371 times. A direct reversal suffices. Other routes can agree by chance.

**Change the preparation.** After seven pairs, issue from 7 and fork at
18’s receipt 73. Reserve the same four units at 16, 0, 0, 0 on every
copy. Admit a prefix on the reply service and the rest afterwards.
Keep both readers’ complete registered prefixes and 18’s reply fixed.

| Units admitted with the reply | Senders booked next at 7 | Reports of 18 | Reply receipt at 7 |
|---|---|---|---:|
| None | 18 | 73 | 113 |
| 16 | 16, 18 | 70, 73 | 114 |
| 16, 0, 0, 0 | 0, 16, 18 | 70, 70, 73 | 115 |

At 7 at most two earlier inlets can pay in that service, one each,
in priority order 0, 16, 18. All three possibilities occur on each
opening. The bound is sharp for this immediate reply. The serial
restriction is supplied by the release protocol. The identical
prefixes cannot certify it. These extra trials were a follow-up
control, outside the original plan.

## What the agreement establishes

Write $X_i$ for receipt $i$ at 7 and $Y_j$ for receipt $j$ at 18.
Assign the pairs $(i,R_{7,18}(i))$ and $(R_{18,7}(j),j)$ respectively.
Coordinatewise order on these pairs gives exactly the ticket order
restricted to those receipts. For example $X_i$ precedes $Y_j$ exactly
when the latter reports at least $i$. Both series reproduce all **5,682**
nonzero latest comparisons in the five books. On the serial trains the
gap from the last known peer receipt to the first reporting this receipt
is 1–4 at 7 and 1–3 at 18. The last receipt at 18 on each train lacks
a later report and is excluded from the finite bounds.

Every positive weighted sum of the two coordinates respects those arrows.
It may order incomparable events. At receipts 8, 9, 11 of 18 the reports
of 7 are 18, 22, 22. Equal weights give successive increments **5 and 2**.
Weights 1 and 8 give **12 and 16**. Those choices agree on order and
reverse the comparison of durations if used as clocks. Neither sum
measures elapsed time by itself.

**A control for gravity.** Constant delivery still fits the ticket
comparisons with unrestricted handling intervals. Collapse a matched
issue and receipt into one ticket, retaining each local order between
tickets. The three opening graphs are acyclic (3,624 and 3,621 tickets
on A, 3,668 on B). A cleared single-unit release appends a chain.
For any chosen positive delivery per link, choose a spacing larger
than all of them. For the purpose of checking consistency, place issues
at that spacing in any topological ordering, and each receipt one
chosen delay after its issue. Every local inequality survives. This is
a per-history assignment with free waits. The sorting index has no
physical meaning and provides no observer with a clock.

An independent duration comparison on the same history, or a measured
restriction on handling, is needed before attributing a delay to
gravity. The experiment establishes receipt order and return readings.
It supplies neither a common physical rate nor the source response in
OW-26 or OW-27.

Run `python3 -IBS read.py` here. With simulator dependencies,
`python3 -IB acquire.py` and `python3 -IB competing.py` replay the
two archives in both traversals. Each `u/v` list in the first archive
starts at receipt 1 of u and gives its reported credit of v.
