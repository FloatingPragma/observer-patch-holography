# How many ticks must a clock distinguish?

**Level-Indexed Repair v0.1 · 2b.** Three neighbours can rule
out a clock that repeats its tick lengths too soon. On the
bounded Level 202 [return circuit](CIRCUIT.md) they need
twelve receipt intervals for one circulating pair. Allowing
each reader a separate rate and its own pattern of tick
lengths does not remove this requirement. With twelve, a
single period duration works across the 85 retained books.
This is a test of possible dates for the recorded comparisons.
Proper time and the final law remain open.

## A contradiction from three payments

Use the train panel, mask 1, rotation one, decreasing priority.
U and V are the two intermediate readers on B's short path to A.
Their registers and B's are

| Preparation | B | U | V |
| --- | ---: | ---: | ---: |
| Complete Level 5 | 2043 | 2046 | 2045 |
| Bounded Level 202 | 65155 | 65158 | 65157 |

Match each outgoing payment to its receipt by the two endpoints
and its ordinal on that directed contact. Report the last receipt
before the issue and the receipt of the payment. On both panels,
V's second payment to U gives V4 before U3, U's second payment
to V gives U6 before V5 and V's fifth payment to U gives V14
before U13. Together with local order they give

    V4 < U3 < U6 < V5 < V14 < U13.

Suppose advancing three receipts always takes the same positive
duration at each reader. Write these durations as P at U and Q
at V. U3 to U6 lies strictly inside V4 to V5, so P < Q. But V5
to V14 lies strictly inside U6 to U13, which is shorter than
U6 to U15. Thus 3Q < 3P. Neither the starting dates nor the
division of the three ticks can resolve the contradiction.

## The shortest admissible pattern

Ask for strictly increasing dates for each reader's receipts.
For a positive integer p, require the date at i+p to exceed the
date at i by the same amount at every available i at that
reader. Different readers may choose different amounts. All
matched precedences must be strict. A reader can send several
times after a receipt. The issues themselves have no fixed cost.

For any inclusion X(a) < Y(b) < Y(c) < X(d), the inner interval
contains at least \(\lfloor(c-b)/p\rfloor\) periods at Y. The
outer interval takes at most \(\lceil(d-a)/p\rceil\) periods
at X. If the first integer is at least the second then the
period at Y must be shorter than the period at X. Two inclusions
forcing opposite inequalities rule out p. The [check](clock_pattern.py)
uses only direct payments for these exclusions.

For the converse, construct dates. Use one unknown date for
each reader and each of the p positions. Advancing one whole
cycle adds N, the total number of unknowns, in arbitrary units.
Require a gap of at least one unit for consecutive receipts,
including the wrap, and for each precedence. For a comparison
from position r in cycle k to position s in cycle m this gives

\[
      t_s \ge t_r+1+N(k-m).
\]

Start every unknown at zero. Whenever a bound fails raise its
target to the required value. The resulting dates are a witness
checked against every inequality. Only a successful assignment
is used for this upper bound. Each list of issues after a receipt
can fit in order between it and the earliest following receipt
it must precede. Initial issues can go before the first receipt.

## Prediction and checks

We found the obstruction on mask 1. Before testing the remaining
words for this question, we predicted the least p would be three
times the smallest cyclic repeat of the four occupancy bits.
We had already studied these same books for the meeting alarm.
We include all sixteen words, each with C off and on.

| Four-bit word | Predicted p | Bounded 202, least p agrees |
| --- | ---: | ---: |
| Empty or full | 3 | 4/4 |
| Alternating | 6 | 4/4 |
| All others | 12 | 24/24 |

On bounded 202 the lower witnesses use just the two contacts
B–U and U–V. U and V alone suffice in 30 cases. On the full
word their own direct exchanges allow p=1. The upper witness
respects all internal payments of all 85 books. It also respects
the delivered marks from both A,B and C,B registrations on
matched replicas. Each positive mark requires the corresponding
foreign receipt to precede the local one. No unrecorded path
through the exterior is assumed. The construction certifies the
listed comparisons only.

On complete Level 5 **all 32 panels exclude every p from 1
through 12**. The lower witnesses here use contacts across the
85 books. The same opening pattern need not support the same
clock throughout a different settlement. The two levels use the
same retained length described in the [replay](CIRCUIT.md#replay).
The reading constrains a clock model on that prefix. It neither
selects unique dates nor fixes a physical unit.

Run `python clock_pattern.py` with assertions enabled in this
directory. The [tests](../../../../test_paired_clock.py)
expand each date assignment in the original order of the books.
