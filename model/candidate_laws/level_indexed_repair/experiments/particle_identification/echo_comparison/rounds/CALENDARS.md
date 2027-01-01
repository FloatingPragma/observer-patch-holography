# All 45 pairs can agree separately while ten clocks cannot

**2b · Complete Level 4 · stock four · seed 20270131.** Use the
[same 90 columns of reports](README.md). Count one tick when an
observer closes a group of incoming payments. On any one observer's
book, compare the longest translated tick interval to the shortest.
Let $F$ bound this ratio on every book. An observer may choose a
different overall rate from every other observer.

* **Every pair separately** admits $F=3$. Even the lower period
  assigned to each observer can stay fixed across its nine comparisons.
* **All ten together** require $F>4.38914$. The [integer construction](calendars.py)
  supplies one consistent assignment to all 12,722 closes at $F=4.38915$.

The translations in this test give additive intervals on the compared
events. They obey each local order and the order of the matched payments.
An assignment is a way to account for the records. No clock outside the
observers, uniform processing rate or lower flight time is assumed.
This is a retrospective consequence of the observed orders.

## A prediction on observer 0's own book

At **3425, 3426, 3427 and 3428** on 0's receipt counter, each receipt
ends an intake. Let $U$ be the duration from 3425 to 3426 and $V$ from
3426 to 3428 in the proposed translation. The other books constrain
the relative lengths of these intervals.

| Allow at most this spread on each book | Every joint fit requires | Elapsed ratio from 3425, final over first |
|---:|---:|---:|
| 4.39 | $U>2.18 V$ | $1+2/4.39\le (U+V)/U<1+1/2.18$ |
| 4.40 | $U>2 V$ | $1+2/4.40\le (U+V)/U<1.5$ |
| 4.50 | $U>V$ | $1+2/4.50\le (U+V)/U<2$ |

In the first row the elapsed ratio lies between 1.4555 and 1.4588,
rounded outwards. This is the kind of local ratio used in the
[two-triad measurement](../../../../openRSI/switch/TRIADS.md).
Here there is no independent reason to choose that narrow tolerance,
no phase trigger on these dates and no claim they measure proper time.
Without a spread limit one can prescribe any increasing dates on 0's
book and insert the rest in an order extending the recorded dependencies.

## How to check the bound

Number each observer's intake closes starting at one. Keep a strict
arrow from the author's close $i$ to the reader's close $j$ whenever
the reader has a mark at least that high. The [priority argument](../../../common_readings/dispatch/REORDER.md#why-the-group-is-fixed)
lets us use either intake order. The marks propagate every order
between these closes. A report follows a chain of payments, and
every such path passes its starting mark or a newer one to the end.
A strict fit on these events extends to an ordering of the intervening
entries. The reports beyond the 0 and 7 counters are reconstructed
by comparing the paid books.

For instance, 32's close 1346 precedes 50's close 1400. After two
ticks there, close 1402 precedes 200's close 1149. Its close 1150
precedes 32's close 1347. Thus **one tick at 32 encloses two at 50
and one at 200 in sequence**. Checking the two interior spans
separately loses the sum.

Write $a_i>0$ for observer $i$'s minimum translated tick duration.
In a loop, follow recorded arrows forward and close the gaps on each
book, sometimes going backwards. The sum of the signed local gaps
is strictly negative because the arrows take positive time. Bound
each forward gap below by its count times $a_i$, and each backward
gap below by its signed count times $F a_i$. Eight loops give the
following strict inequalities, with each row read as left $< F$
times right.

| Left | Right |
|---|---|
| $2a_{200}$ | $a_{194}$ |
| $2a_{200}+a_{194}$ | $a_{50}$ |
| $2a_{50}+a_{25}+a_7+a_8$ | $a_0$ |
| $2a_{50}+a_8$ | $a_{25}$ |
| $2a_{50}+a_{25}+a_8$ | $a_7$ |
| $2a_0+a_7+a_{25}$ | $a_8$ |
| $6a_{50}+4a_0+3a_8+3a_{25}+a_7$ | $a_{200}+a_{32}$ |
| $4a_{32}+2a_{194}$ | $a_{200}$ |

The reader verifies every arrow, sums the gaps and multiplies these
inequalities by the eight positive integers in **LOW**. At 4.38914
the sum of left minus right, including the factor, has nonnegative
coefficients throughout. This contradicts strict negativity.

For the local prediction put $V=2a_0+x$, $x\ge0$. In row six the
two forward ticks are precisely $V$. In a copy of row three the
backward tick is $U$. Suppose $U\le rV$. Replace the bound on that
backward tick by $r(2a_0+x)$, retain the original row as well and
repeat the positive sum using **TEST**. The same contradiction results
at each tabulated pair $(F,r)$. The other side of the interval follows
from $U\le F a_0$ and $V\ge2a_0$.

Run **python3 -IBS calendars.py**. For each upper construction the
reader assigns integer dates, then checks *all* marks, repeated marks
included, and every tick directly. The lower periods and multipliers
were found by numerical search. Their verification needs only integers
and rational arithmetic.
