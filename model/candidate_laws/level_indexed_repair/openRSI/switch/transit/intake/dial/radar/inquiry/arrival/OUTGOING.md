# A clock comparison that survives all six intake orders

**2a and 2b · Bounded Level 202 · seed 1486 · reversed 00020001.**
What can 38 predict about the other two observers when 23 is free
to enter incoming payments in any of six orders? Count **departures**
at both ends. On 144 new preparations 38's bill and the length of
its book predict two sharp limits. Both limits, and every comparison
between the selected departures, survive all six choices.

[Signed journals and bills](outgoing.json.gz) · [Reader](outgoing.py)
· [Native preparations](outgoing_native.py) · [Receipt comparison](SPREAD.md)

## Ask 38, then open the other books

Use the [two purchases](THRESHOLD.md) with 40 starting first.
At receipts $7+3n$ and $8+3n$ of 38 split a total of five through
eight grants, zero, one or two early. Use $n=5,12$. As in the earlier
test, serve 38 six times on an isolated copy at the second cut.
Let $K$ count the additional units needed to do those jobs.
Let $L$ be 38's number of signed entries at that cut minus $6n$.
Only these two local readings select the row. The apparatus supplies
the opening, menu and copy. It makes no promise that an answer from
the copy arrives at the original observer before a particular event.

Call the successive issues from 40 to 23 $P$, **all** issues at
23 $A$, and just those issues at 23 paying 40 $B$. Index each
list from one. For any such list its spread is its longest gap
divided by its shortest in a proposed strictly increasing comparison.
No clock origin, equal spacing or speed is required.

| Reading at 38 | Spread of A times spread of P exceeds | Spread of B times spread of P exceeds |
|---|---:|---:|
| $L=17$ or $18$ | 3/2 | 4/3 |
| $L=19$, $K=5$ | 11/8 | 6/5 |
| $L=19$, $K=4$ or $3$ | 3/2 | 4/3 |
| $L=19$, $K=2$ | 27/16 | 3/2 |

For example, if payments along the direct link are evenly spaced
at 40, the strongest row requires some direct gap at 23 to exceed
another by more than half. If 40's payments vary too, only the
product is forced. The two columns are separate optimizations.

## Two short witnesses give each answer

All records give $A_{10}<P_8<P_{11}<A_{14}$ and
$B_1<P_2<P_6<B_3$. For the second comparison read each cell of
the following table as an interval **inside** a P interval.
Restore the omitted shifts by adding $6n$ to A indices, $2n$ to
B indices and $4n$ to P indices.

| Same rows | A inside P | B inside P |
|---|---|---|
| 17 or 18 | 19–25 inside 14–17 | 7–9 inside 14–17 |
| 19, 5 | 14–25 inside 11–17 | 6–9 inside 12–17 |
| 19, 4 or 3 | 14–22 inside 11–15 | 6–8 inside 12–15 |
| 19, 2 | 16–25 inside 12–16 | 6–9 inside 12–16 |

In the last row, four A gaps surround three P gaps, but nine A
gaps fit inside four P gaps. Dividing the two constraints gives
$(3/4)/(4/9)=27/16$. The other entries follow by the same
division. The variation with K rules out a single universal sharp
limit from changing only 23's intake priority. The work test alone
does not explain the distribution of elapsed time.

**Why sharp.** Every comparison between an issue at 23 and P
must cross their direct link. For each issue take the last P
already received and the next P after its own or a later payment
back to 40 has arrived. These are its full lower and upper
constraints from P, allowing a missing end. The reader matches
the signed tickets and checks the two passive registrations. It
finds identical lists of these constraints for each fixed choice
of shift and grants across all six intake orders.

Set the P spacing to one for a limiting example. Allow each gap
on the other list to range between the two witnessed ratios.
Translate its feasible interval by this gap interval and intersect
with the next pair of constraints. The [interval check](spread.py)
never empties on any of the complete windows. This gives weak dates
at the bound. Mix with an arbitrarily small positive fraction of
a strict ordering to obtain strict dates approaching it. Unselected
entries can be inserted in order between the fixed events. This
argument assumes only recorded precedence and allows variable
handling and delivery.

The earlier six-unit and dose panels suggested these predictions.
On the new shifts all 144 sets of eight signed books are distinct.
Each was reproduced under both service traversals. These are
deterministic controls. The same fixed price at 38 can coexist
with different receiver priorities. The result isolates a timing
constraint that survives this change. It supplies no conversion
from the bill to source mass or from the gaps to gravitational delay.

Run `python3 -IBS outgoing.py` here. With the native simulator and
NumPy, `python -IB outgoing_native.py` verifies the full archive.
