# Can neighbouring accounts tell when repair is complete?

**Yes, for a specific pair of local readings.** Compare the payer's
current budget for a working contact with the recipient's count on
that contact. On any causal cut of ordinary service, the total gap
is exactly the unspent surplus plus the number of working payments
still in flight. All accounts agree precisely at the complete record.
No observer needs a stopping message or a scheduler date to compute
its own side of this comparison.

This gives [R3 of the consensus theorem](../../../../../paper/reality_as_consensus_protocol.tex#L246)
for this page on level-indexed repair v0.1. The page is a proposed
observable of the existing books. It need not agree during repair.
Other proposed pages [fail in opposite ways](../../LOCAL_HISTORY.md).
Agreement for arbitrary questions, agreement under refinement and
the final law remain open. The [clock test](WAIT.md) uses the same
funding calculation to time an issue that just became affordable.

## 1 · The two sides of the page

Fix a finite ordinary opening, the contact map, the opening hands
and the incoming priorities. Allow initial vacancies. Every working
station must have a working neighbour and a path to collection. Work
component by component. Use only a prefix of each local book. If a
receipt is present, its issue must be present. A transfer to a collector
retires the unit at issue. A collector has no book. There are no later
grants or laboratory holds.

For a payer i let A be its opening stock plus receipts in its prefix.
Set aside one resident if possible. Subtract the C units already
paid to collectors. The resulting **budget for working contacts** is

\[
 B_i=\max(0,A-1)-C .
\]

Start the cyclic door list at the opening hand. Delete the collector
doors. Apportion \(B_i\) places in this list, wrapping around as
needed. The number of places for j is i's report to j. It uses no
count of working issues, no recipient book and no final holding.
In the opposite direction j simply counts the payments it received
from i. Put both directed comparisons on each undirected contact.

The budget is a balance after actual losses. An unpaid unit stays in
that balance until used. A collector payment can therefore reduce a
budget. Promising delivery of every place would be wrong. The
cyclic allocation is the one that assigns every budget increment to
the next working door in the existing order. It is a choice of shared
question. It does not change where a payment goes.

## 2b · Proof for all causal cuts

Erase collector issues from the actual issue prefix. The remaining
working destinations form a prefix of the same cyclic working list.
They occupy at most \(B_i\) places because an issue cannot spend the
resident. The receipts so far select a sublist of those places by
directed ordinal. Hence **no directed gap is negative**.

If i issued W working payments and its neighbours received H of
them, then its total gap is

\[
 B_i-H = \max(0,A-C-W-1)+(W-H).
\]

The first term counts units still spendable at i. The second counts
working issues whose matching receipts lie beyond the cut. Sum over
payers. Equality of all reports holds exactly when no unpaid surplus
and no outstanding deliveries remain.

To see why this characterizes the end without a common clock, take
the earliest omitted entry in any service order extending the books.
An omitted receipt would have an included issue. An omitted issue
would be affordable from that station's included local prefix. Both
contradict zero gap. Conversely all receipts have arrived and no
station can pay at the end. The final two empty service checks write
nothing. This criterion distinguishes completed records, irrespective
of when the program sets its flag.

[SettlementAccounts.lean](SettlementAccounts.lean) checks the prefix argument, the gap
identity, agreement on all sides and the logical equivalence given the
remaining-event condition. The application to rotor service and the
earliest omitted entry argument above supply its premises. It does
not verify the C implementation.

## 2a · Why the boundary matters

Give 33 two units with its hand at the collector. Give everyone else
one. Its working cycle begins with 20, then 24. Station 33 has one
budget place for 20. Station 20 sees zero. The only payment retires
the unit at the collector, closing the gap. Both working neighbours
have empty books throughout.

This also gives two exclusions. Ignoring paid collector losses leaves
a false disagreement at the end. Precharging the collector predicts
the final working counts too early. In fact any forecast constrained
between the count already delivered and the final delivered count is
zero on both cuts. No such forecast can give R3 on all these openings.
An isolated working station with only collector doors would have no
contact to check and is excluded explicitly.

## Checks on full executions

The [reader](accounts.py) checks the opening, each group of issues
before delivery and each completed group. The archived group sizes
select cuts for the test. They never enter either local reading.
At each cut the separate control checks whether **any** word remains
in **any** book. It matches every ticket and payload at both ends.

| Preparation | Service groups including empty checks | Initial gap | Gap after first group | Final working tickets | Collector payments |
|---|---:|---:|---:|---:|---:|
| Level 0, stock four | 127 | 114 | 111 | 3,070 | 114 |
| Same, priorities reversed | 127 | 114 | 111 | 3,070 | 114 |
| Level 0, mixed vacancies | 162 | 101 | 99 | 2,645 | 97 |
| Level 0, last payment at 33 | 4 | 1 | 1 | 0 | 1 |
| Level 1, stock four | 1,013 | 474 | 471 | 77,018 | 474 |

All five start from seed 1477, placement 1. Mixed stock at register
h is \((5h+2)\bmod8\). The first 54 delivered tickets in the standard
opening already match. The budget detects 111 missing units across
54 directed comparisons. The [contact check](acquire.py) also finds
at least two working neighbours per working register on the ordinary
complete Levels 0–5, and at least one on the supplied 202 patch.
These last checks concern the graph only.

## Scope of consensus

The [integer descent](DESCENT.md) gives R1 on the same records.
Keep the [order and protected data](../../LOCAL_HISTORY.md) fixed as
in ordinary service. The permitted changes of traversal reorder
independent work within a stage. The resulting histories join at
the end of that stage, and the opening and earlier entries are
preserved. These are the R2 and R4 statements for this choice of
execution. Reversing receipt priority changes the opening.

Agreement is the conjunction over all contacts. No claim follows
that one station learns the whole sphere has stopped, that it gets
a message across a silent contact, or that its settled work is a
particle. The cumulative readings can be compared when the books
are brought together. No extra packet was transmitted.

## Replay

Run `python3 -IBS accounts.py`, `python3 -IBS rank.py` and
`python3 -IBS waiting.py` in this directory with Python 3.11 or later.
[Plan](PLAN.md) · [Local books and cuts](cuts.json.gz) · [Independent groups](private.json.gz)
· [Marked source and controls](marks.json.gz)

On Linux with NumPy and a C11 compiler, `python3 -IB acquire.py`
compares new settlements against the archives, reversed traversal
and the scalar implementation. Run `lean SettlementAccounts.lean` with the
repository toolchain for the finite lemmas.
