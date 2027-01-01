# Can gradual changes in the clock rate fit all the receipts?

**2b · Level-indexed repair v0.1.** On the original bounded Level 202
train, even if each reader can change its rate after every receipt,
one gap must differ from the next by a factor above **2.7165368**
on maximizing paths. On the original complete Level 5 train the
gaps can all be equal. Exchanging the order within intakes exchanges
these conclusions on the same panels. The final law remains open.

Use the [named readers and payments](README.md) and the [first
24 receipts](RECEIPTS.md#what-to-read) at each of S, C and R.
Let q be the largest adjacent gap ratio at a single reader, larger
over smaller, maximized over these three readers. Require positive
durations with causal matches. For each indicated enclosure let the
sum of the local parts of the detour be at most G times the outside
duration in common units, with \(G\ge1\). Maximizing paths give G = 1.

The table bounds the **infimum of q at G = 1**. The first three
intervals have width one ten-millionth. In those rows the lower
endpoint also gives a strict lower bound on **Gq**. No repeated gaps,
common clock origin or equality of the three rates is assumed.

| Order, first matching row | Count | Lower endpoint | Upper endpoint |
| --- | ---: | ---: | ---: |
| (1,3,4) | 1 | 2.7165368 | 2.7165369 |
| \(c+s<5\) | 2 | 1.9746833 | 1.9746834 |
| \(r=4\) | 5 | 1.9718290 | 1.9718291 |
| Other orders | 10 | 1 | 1 |

The [repeating constructions](RECEIPTS.md#changing-only-the-intake-order)
already give the last row. Equal gaps themselves repeat, so exactly
three orders attain 1 when handling takes positive time.

## Two neighbours of a span

Write \(Q=Gq\). In the [notation of the receipt table](RECEIPTS.md),
\(x_i,y_i,z_i\) are the three successive S gaps starting in block i.
At C and R the first two gaps total \(A_i,B_i\) respectively.
The third gaps are \(U_i,V_i\). Blocks run from 0 to 7. A third
gap exists only through block 6.

When \(c+s<5\), S1 to S3 encloses C1 to C3 and C3 to the next
C1 encloses S3 to the next S1. Thus \(Gx_i\ge A_i\) and
\(GU_i\ge y_i+z_i\). Consider this list of 15 positive durations.

\[
 x_0,U_0,x_1,U_1,\ldots,x_6,U_6,x_7 .
\]

An interior duration times Q covers the sum of its neighbours.
Indeed \(qA_i\ge U_{i-1}+U_i\) by adjacency at C, and
\(q(y_i+z_i)\ge x_i+x_{i+1}\) by adjacency at S.

When \(r=4\), S4 to the next S1 encloses R4 to R6, and R6 to
the next R4 encloses the next S1 to S4. Thus \(Gz_i\ge B_i\)
and \(GV_i\ge x_{i+1}+y_{i+1}\). The same argument applies to
this list of 14 durations.

\[
 z_0,V_0,z_1,V_1,\ldots,z_6,V_6 .
\]

At either end use the sole neighbour divided by Q for the missing
one. For instance, the last gap in \(A_0\) is at least \(U_0/q\)
and the first at least \(U_0/q^2\). At the other end of the second
list \(x_7\ge z_6/q\) and \(y_7\ge z_6/q^2\).
Replacing q by Q in the extra divisor only weakens each bound.

## When both comparisons apply

At (1,3,4) use the longer routes through **both** neighbours
in [the receipt calculation](RECEIPTS.md). Take the vector

\[
 v=(A_0,B_0,A_1,B_1,\ldots,A_6,B_6,A_7).
\]

Put \(B_7=0\) only in the following maximum. Define
\(d_i=\max(A_i,B_i)/Q\). Adjacency gives \(y_i\ge d_i\).
The routes through the other reader give

\[
 GU_i\ge d_i+B_i=:u_i,\qquad
 GV_i\ge A_{i+1}+d_{i+1}=:w_i,\qquad 0\le i\le6.
\]

It follows that

\[
 QA_i\ge u_{i-1}+u_i,\qquad
 QB_i\ge w_{i-1}+w_i .
\]

Here \(u_{-1}=u_0/Q,\ u_7=u_6/Q,\ w_{-1}=w_0/Q\)
by the same end argument. There is no inequality for \(B_7\).

## Checking a number without trusting a fit

In each case divide the required sums by Q and call the resulting
vector \(T_Q(v)\). All its entries increase weakly with v and
decrease weakly with Q. Scaling v scales the whole result.
Feasibility requires \(v\ge T_Q(v)\).

For each lower endpoint L the [exact calculation](drift.py) gives
a positive integer list p with \(T_L(p)>p\) in **every** entry.
If \(Q\le L\), take the smallest ratio \(a=\min_i v_i/p_i\).
Then \(v\ge T_Q(v)\ge aT_L(p)>ap\), contradicting equality
at the minimizing index. The test vectors can be found by iterating
\(p\mapsto p+T_L(p)\) with rescaling. Only the rational inequalities
are needed for the proof.

For each upper endpoint the same file supplies dates for all 72
receipts using exact fractions. It sets the S gaps first, then
places the inner C or R receipts just inside the enclosing S span.
It divides that inner span in proportion to the adjacent outer gaps,
using the end convention above. The other reader, when present,
gets dates close to the S receipts. The check compares all 22
adjacent pairs per reader. It checks every dated receipt against
the latest dated one in its causal past across all 85 books,
including the [positive reports](MARKS.md). The remaining operations
can be inserted in causal order between the dated ones. Differences
of these dates satisfy G = 1.

This answers a question about **possible** dates. It supplies
neither an instrument that reads them nor proper time for a path.
A clock marking [only the first arrival of an intake](RECEIPTS.md#a-different-choice-of-tick-survives)
still escapes the bound. Run `python -IBS drift.py` here.
