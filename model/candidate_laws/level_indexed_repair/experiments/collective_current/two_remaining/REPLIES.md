# Which returns did a local clock miss?

Register 123536 recorded two more receipts from credit 45 to
47 and another two from 47 to 49. The first interval has a
two-payment return. The second has a four-payment return.
**The neighbours predicted the difference with the entire
book of 123536 closed.**

These are ordinary records of [level-indexed repair v0.1](../../../RULE.md).
The final law remains open. [Plan](REPLIES_PLAN.md) ·
[Reader](replies.py) · [Native runs](replies_run.py) ·
[First group](replies.json.gz) · [Held group](turnbacks.json.gz)

## 2a · One observer's two readings

Use seed 86063. An intake is one group of consecutive receipts.
An immediate issue is among the first three issues after the
intake and before another one. Match the nth payment on a
directed contact to the nth receipt on that contact.

| Credit at 123536 | Payers and their ticket numbers | Next return through |
| ---: | --- | --- |
| 45 | 123633 (13), 129289 (17) | 129289 |
| 47 | 123543 (16), 129289 (18) | 123633, 123592, 123633 |
| 49 | 123633 (14), 129289 (19) | 123543 |

At credit 47 the station sends ticket 17 to 123633. This
neighbour pays 123592 on ticket 14. The reply is ticket 21.
Register 123633 then sends ticket 14 to 123536. Each next
payment is immediate. The receiver has no intake between
the departure group and the returning group. It has missed a
receiving opportunity. Nothing in its own receipt count marks
that silence.

## 2b · Recovering a whole intake history

Withhold one even register X. Give the reader the books of
the other working stations within five contacts. They include
both their own issues to X and their receipts from X.
They give no ordering across stations. The task is to recover
the grouping and order at X, including intervening silences.
The comparison uses completed prefixes. An observer making
a prediction before the neighbours act would have less evidence.

Each working register opens with stock four. The [service
rule](../../../RULE.md) makes every intake fund an immediate
payment, so two intakes cannot merge in a book. Give the
neighbours' first intakes comparison number zero. They all
include the first issue from X on their contact. X paid all
three on its first visit. Use the other tickets to compare
later groups.

* An immediate payment advances the comparison number by one
  from its funding intake to the receiving intake.
* Successive intakes at one station advance by at least two.
  A station can receive only on alternate visits of the two lanes.

The first rule fixes differences within each connected group of
intakes. Between groups, propagate lower bounds from the local
inequalities. Reverse the inequalities to bound the negatives
of the comparison numbers. An equal lower and upper bound
identifies the occasion. The reader uses no dates from the
executor. These numbers specify which opportunities agree.
They carry no unit of duration.

Divide each identified sender number by two to number the
possible intakes at X from zero. At each occupied number, order
the receipts by the supplied priority. The first method needs
every ticket to have a number. It succeeds on 93 of the 102
books in each batch.

### The missing comparison is a reply to X itself

In the incomplete books, each undated payment to X comes
immediately after a single receipt from X. This is where the
local funding rule helps. X paid three at the opening. It has
no reserve after that. Each intake can bring at most three,
so the next dispatch uses exactly the number received. All
three contacts work.

Try each possible first door. In order of receipt, credit
number $j$ starting at one funds issue $j+3$ in the cumulative
count. Thus the predicted door is the opening door advanced
by $j-1$ places. The ticket number on that door is
$2+\lfloor(j-1)/3\rfloor$. This counts issues without assigning
a particular incoming unit to a particular exit.

Test every remaining placement of the undated replies. A
reply relying solely on X must follow a previous occupied
occasion at X, unless funded by the opening. Hence $m$
undated replies can extend the last dated occasion by at
most $m$. Check the neighbours' receipt numbers, their bounds
and the order on each contact. A reply beyond the captured
prefix may be absent on the last occasion. Retain all surviving
answers. These tests are necessary. Since the actual books
supply a solution, agreement on an answer suffices.

| Ordinary Level 202 windows | First six | Held six |
| --- | ---: | ---: |
| Receiver histories with all intakes recovered | 102 | 102 |
| Intakes | 5,361 | 5,365 |
| Receipts | 14,137 | 14,143 |
| Tickets requiring the reply test | 14 | 13 |
| Wrong histories if neighbours only count intakes | 40 | 39 |
| First doors identified | 84 | 85 |
| First doors with three possibilities | 18 | 17 |

All reconstructed intake lists match. In the 35 ties the
recorded dispatches are all complete turns. A rotation changes
the order in the withheld book and leaves every exterior
payment set unchanged. The service delivers by receiver
priority. These three settings therefore give the same exterior
contact records on this window.

### Check the inferred silence on actual returns

Open the receiver's book. From each intake follow only positive
immediate payments for up to ten contacts within the same
panel. Ask for a path to the next intake at the starting register.

| Path length in payments | First six | Held six |
| --- | ---: | ---: |
| Two | 5,149 | 5,168 |
| Four | 44 | 40 |
| No path found | 66 | 55 |

All 84 predicted silences have a four-payment witness. The
121 untraced intervals remain without this additional check.
Samples overlap. Each book is withheld separately.

For 82 of the 84 long returns and both intervals in the example,
the same contacts also have the [early calibration tickets](CLOCK.md).
Suppose each directed immediate contact has a repeatable positive
delay between intake completions. Two consecutive odd-to-even
matches equate the early intervals at both ends. The immediate
even-to-odd payment from the first intake to the second makes the
sum of the two directional delays equal to that interval. Hence
the two closed paths in the example take one and two such
intervals. Each outward contact in the longer path has its
reverse. The early tickets tie both contacts to the same unit.

The repeatability premise matters. Start with one unit per
transfer. Increase the assigned date of the intake ending at
credit 47 by a quarter unit. Every positive transfer remains
forward, the early readings agree, and the two intervals change
from 2 and 4 to 2.25 and 3.75. An independent duration standard
must distinguish these descriptions to infer proper time.
[Three identical local words](WORDS.md) test how much
dependence on the surrounding payments a ratio can tolerate.

## 1 · How many gaps preserve a direct echo?

There is a sharp guarantee on the [busy apparatus](MIRROR.md).
With $N$ missing payments in flight, at least $3-N$ doors at
each station give an immediate reply between successive
receiving opportunities inside the tested region, for $N$
at most two. Suppose the station omits $k$ outgoing payments.
The other $3-k$ reach distinct neighbours. A neighbour that
receives all three must pay back. Each such neighbour failing
to return needs at least one of the $N-k$ other missing
payments, since the station paid it. At most $N-k$ of the
$3-k$ replies can therefore fail.

Across the measured intervals with one gap, 944 had two
echoes and 44,704 had three. With two gaps, 54 had one,
2,072 had two and 50,504 had three. The two preparations
launching all three gaps together retained an echo on each
observed interval. The bound can fail when three gaps start
apart.

In the [separated control](reply_control.json), station 2035
on Level 5 receives only from 1940, pays it and receives from
the other two neighbours. The same happens at 65181 through
65170 on the Level 202 chart. Both endpoint groups are
nonempty. Neither has a direct return between them. Restoring
the missing input to E from F restores the reply.
The [control design](REPLIES_PLAN.md#sharpness-control) names
each door. The control settles on the whole Level 5 sphere and
on both reflected-experiment exteriors for Level 202.

## Reproduce the comparison

Use `python -IBS replies.py` in this directory. With NumPy and
a C11 compiler, `python -IB replies_run.py` settles the openings,
reverses independent work on replay and verifies the archives.

For each ordinary seed from 86057 to 86068 the two absorbing
exteriors have radii 118 and 120 about home 61797. The records
within nine contacts agree through the retained 106 services.
The [interior certificate](joint_sphere.py) checks the contacts,
collector rule and protected homes. Since $106+9<118$, the
ordinary readings transfer to the complete sphere on this
preparation, with matching initial directions in the contributing
region. The same local argument covers Levels 9 through 202.
The prefix size is a laboratory choice. It supplies no clock rate.
