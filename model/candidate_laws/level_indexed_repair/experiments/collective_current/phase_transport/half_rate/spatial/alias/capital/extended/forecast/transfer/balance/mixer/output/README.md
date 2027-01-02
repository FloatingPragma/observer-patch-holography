# Who can spend the earlier payment?

**2a and 2b · OW-03 and OW-30 · Retrospective.** The [two-grant detector](../README.md)
changes which of two neighbours pays the other first. The earlier credit
lets C and B complete one extra job each at their respective appointments.
A third observer N has **less** available at its appointment. All three
catch up on the same short lists of payments.

[Original copies](../pages.json.gz) · [Delayed copies](../delayed.json.gz) ·
[Direct purchases](purchases.json) · [Reader](read.py)

## A comparison on both books

Keep the left and middle launches, both grants and the delay fixed. Swap
the right launch between f and o. There are 384 such pairs, counting both
scans. The 192 pairs with a blank or double middle also have the same
two [previous work totals](../../ten/README.md) within each pair.

| Station | Bounded Level 202 | Complete Level 5 |
|---|---:|---:|
| D, original detector | 65252 | 1616 |
| W, D's clock payer in the comparison | 65255 | 1623 |
| C, next receiver | 65277 | 1641 |
| B, recipient of the left grant | 65278 | 1646 |
| N, a neighbour of B outside the launch rings | 65275 | 1645 |
| U, Y, other payment partners | 65266, 65273 | 1576, 1643 |
| A, Z, N's other neighbours | 65268, 65258 | 1578, 1656 |

Count each direction separately after the cut. Write $h=5-m+d$, with
$m$ the number of middle launches and $d$ the delay in primary receipts.
Call D's payment number $h+1$ to C **early** if D issues it before its
$h$th receipt from W. Otherwise call it late. The right companion bit at
release predicts early for one and late for zero. An odd delay reverses
this prediction.

Compare **ticket $h+1$ in each direction between C and B**. On every
early copy C issues first, B receives and then replies. On every late
copy B issues first, C receives and then replies. Both endpoint records
agree. This is a change of causal order visible beyond D. It needs no
assumed duration for an intake.

## A fixed price test

Take the $2h$th new intake at C and B. At N use its $(h+2)$nd new receipt
from B. These are local readings. From the end of the launch, without a
cut marker, use intake $2k-1+2h$ at C and B, and receipt $k+h+1$ from B
at N for appointment $k$. At each site both copies have the same launch
tickets, initial accounts, cut and local entries before the chosen group.

Use **separate copies**. At the chosen intake let that worker pay three
times, holding all other senders. Each order pays once through every
door in the same order on both copies and restores the starting door.
Before that intake the worker has one resident and nothing spendable.
Its ordinary next output spends exactly the incoming count $r$. Thus
the fixed job needs at least $3-r$ grants. On refusal, grant one and
retry. This attains the minimum and leaves nothing spendable.

| Worker | Order | Early grants | Late grants | Unassisted output by intake, early / late |
|---|---|---:|---:|---|
| C | D, B, U | 1 | 2 | DB, U / D, BU |
| B | C, Y, N | 0 | 1 | CYN, C, YN / CY, N, CYN |
| N | B, Z, A | 2 | 0 | B, ZA, B / BZA, B |

The last column follows ordinary service on **unbought** copies. For
example, C receives U and D together on the early copy. It can pay D and
B before B's reply. On the late copy it receives U alone, pays D, then
receives B and D together. After the next intake C has received from
U, D and B and paid D, B and U in either case.

N has four exceptions on complete Level 5 with blank middle, fourth cut
and zero delay. Its late bill is **one**. Its unassisted outputs are
B, Z, AB versus BZ, AB. Even here N completes the same four payments
by the next receipt from B.

## Checks and limits

* With neither grant or only the left one, C's chosen group has one
  receipt on both copies. Giving only the right grant restores the
  one-versus-two count but changes the first output door on 192 of 320
  trials. The left grant matters for comparing the specified jobs.
* We also placed twelve [native orders](native.py) on complete Level 5,
  scan zero. The first-cut cases `fbf` and `fbo` cost (2,1,0) and
  (1,0,2) at C, B, N. The fourth-cut cases `f-o` and `f-f` cost
  (2,1,1) and (1,0,2). Every fourth request failed. Only N's book covers
  its links with A and Z in the 52-site archive. The native follow-up
  also checks A's and Z's books in these four runs.
* A price here concerns access to work **at a deadline**. Each site
  completes the same listed jobs without further grants if allowed to wait.
  The separate prices share payment paths. Adding them would count
  overlapping resources. This test measures a change in when work can
  be done. It supplies neither a transported particle energy nor a
  conversion from grants to energy.

Run `python3 -IBS read.py` here. In the native environment run
`python3 -IB native.py` to compare the twelve orders byte for byte.
Each purchase records launch, cut, worker, command pairs (grant flag,
return code) and payments (recipient, issue entry and code, receipt
entry and code). Code 8 is a refusal.
