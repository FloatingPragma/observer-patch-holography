# Six payments and two returns test a work ruler

**2b · Same bounded opening and preparations as the
[receipt test](README.md).** We can remove the choice of clock
origins, the individual prices of dispatches and the choice of a
common integer purchase. The relative prices of three receipt
gaps and one interval at 16 remain assumptions.

## What the observers compare

In the [U52 experiment](PLAN.md), after U51 give 52 and 54
one unit each, independently delaying either until U52.
Include both short sources and Early and Late. On the blank,
match the following events at j = 53. These are one-based
operation numbers after the preparation cut for Early with 52
paid first. An operation number identifies a record on one book.

| Issuer | First issue and recipient | Next issue and recipient |
|---|---|---|
| 16 | 326 → 33 at 302 | 327 → 7 at 330 |
| 18 | 334 → 7 at 331 | 335 → 35 at 307 |
| 52 | 285 → 35 at 308 | 286 → 33 at 303 |

Between U53 and U54 (operations 325 and 331 at 16), 7 sends
back at its operation 332 to 16 at 329. Observer 33 sends back
at 306 to 16 at 331. The [reader](read.py) matches the orders
by door and ordinal on all 16 lists. It finds the same pattern
at j = 52–55, 60–63 and 69–70, ten times per list. These include
repeated records.

Let a7, a35 and a33 denote the gaps between the two receipts at
each recipient, in local order. Let P be the interval from U53
to U54 at 16. Convert the intervals to common units using the
[proposed receipt prices](../issue_pair/CONTACT.md), correcting
only the arrival from 52 at 35 and 33. With τ = 1/1536,

    P = 12
    (a7, a35, a33) = (1, 1 + 140τ, 1 + 141τ)
    A = a7 + a35 − a33 = 1 − τ.

The proposed prices give this A on all 160 matches. The two
source labels repeat the same 80 comparisons. The records fix
the pattern of receipts. The value of A/P is supplied.

## One necessary inequality

Label the six directed links in row order from the table. For
any six values write S for their alternating sum, first minus
second in each row. Use g16, g18 and g52 for the three strictly
positive issue gaps. If d is the duration from issue to receipt,
then

    S(d) = A + g16 + g18 + g52.

Indeed the differences of arrival dates are later minus earlier
at 7 and 35, earlier minus later at 33. Subtracting the issue
dates adds the three gaps. Each observer's origin cancels.
With all g equal to τ this recovers 769/768.

Test the proposal d(u,v) = k L(u,v) + s(u) + r(v), with k
positive, L a symmetric work length and fixed nonnegative
delays at each sender and recipient. This includes both return
directions. The endpoint terms cancel in S. Both round trips
begin after U53 and finish by U54. Each includes a positive
turnaround. Write M for the larger of L(16,33) and L(16,7).
Then

    k S(L) > A,       2 k M < P,
    B = S(L)/(2 M) > A/P = 1535/18432.

This test allows a free scale for each trial. It does not assume
equal delays in the two directions. Link-specific delays beyond
those of the two endpoints are outside this test.

## Buy work on separate copies

After U52 add n units at just u. Let D(u,v) be the additional
issues recorded at v through clearance compared to the blank.
The [earlier ruler](../../../../../../../../../../read.py) takes

    L(u,v) = √W(u,v)
    3n W(u,v) = D(u,u) + D(v,v) − D(u,v) − D(v,u).

The full books of the unbought blank determine the timing test.
The proposal to test is that the work measurement on separate
copies prices travel on that blank. Here are the integer
numerators from [native purchases](acquire.py) on the first
short source with 52 paid first on Early, in the same order
as the table, plus the third payee of 16.

| n | 16,33 | 16,7 | 18,7 | 18,35 | 52,35 | 52,33 | 16,29 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 7 | 6 | 7 | 9 | 6 | 5 | 7 |
| 6 | 14 | 12 | 12 | 12 | 12 | 12 | 11 |
| 12 | 24 | 24 | 24 | 23 | 25 | 24 | 24 |

Only **n = 4** passes the inequality for both returns on this
continuation. With only the return from 7 and the same P bound,
9 would also survive. Two further tests distinguish four.

1. **An additional round trip on the original books.** At
   18, receipt 332 precedes issue 334 to 7. Observer 7 receives
   at 331 and pays back at 333. Observer 18 receives at 336.
   The [local schedules](../issue_pair/RECEIVER.md) assign
   10 to 332–336 at 18 and 3 + τ to 331–333 at 7. Hence
   2 k L(18,7) < 7 − τ. At four, the six numerators are
   (7,6,11,9,9,7), so S(L)/L(18,7) = 1 − √(6/11).
   Thus k S(L) < (7 − τ)(1 − √(6/11))/2 < 0.916, below A.
   These two extra intervals use the proposed schedules.
2. **Keep only the first test and change later funding.** On
   separate copies, after the fifth further receipt from 33 at
   16 after U52, give 7 one more unit. Trigger on the same
   directed ordinal on every purchased copy. On the two blanks
   all six earlier operation lists agree through both returns.
   [The control](FOUR.md) was selected from terminal counts.
   [Native runs](four.py) on both sources and sender orders
   return (8,8,8,8,7,8). Now S(L) is negative even for any
   strictly increasing common conversion of these six prices.
   No positive scale can give A. This excludes a single fixed
   purchase size across the two continuations for the stated
   square-root ruler. It leaves open a measurement ending
   before the additional funding.

Two simpler tests use more assumptions. Keep the proposed
origins and let d = k L without endpoint delays. The first
two payments arrive 5½ and 4 after U53 in that comparison.
The first goes out earlier. Hence d(16,33) − d(16,7) > 1½
and d(16,7) < 4. The ratio of squared lengths must exceed
121/64. Its maximum is **19/16**, reached at nine. Alternatively,
with endpoint delays but fixing d(16,7) = 2, the calculation
gives k S(L) ≤ 2 S(L)/L(16,7) < 0.71 whenever S(L) is positive.

**Sensitivity.** At fixed P, allow each of the three intake
gaps to vary by at most e. If B is positive the first test
requires 3e > A − P B. At six this requires e > 0.1847.
For n ≥ 4096, B < 1/24, so e > 0.1664 is necessary. On the
changed continuation at four, A must become negative, requiring
e > A/3. These bounds concern the assigned durations. The
counts are exact. Passing an inequality alone gives no fit.

## Why the calculation covers every positive integer

The [same-budget theorem](../../../../../../../../../../../../../../../../../../../../../../../../../../../retained_source/shell_balance/Balance.lean#L122)
applies to legal staged grants on one starting book, fixed cyclic
doors and stable endings. The collector never pays. In each
history all homes that pay in the other end with at most one
unit. One can therefore clear the blank first and add the
purchase a unit at a time. Follow each unit until retention
or collection. The issue counts equal those for the purchase
made at U52. Infinite payment is impossible on this finite
opening since infinite visits propagate through cyclic doors
to the collector with finite funding. The acquisitions check
identical cleared stocks and next doors on all original blanks.
We do not equate histories with different total grants.

The [calculation](work.py) counts each integer from 1 through
4095 this way and checks the native examples above. For the
remaining integers it uses the following uniform bound, on the
mathematical rule with enough space for the books.

Ground the collector at zero. On the 6,426 active homes the
operator Q is three times the identity minus the adjacency
matrix. The reader checks reciprocity and a path to ground
from every home. Thus Q is positive definite by its edge energy.
For a link u,v write b for the difference of their unit vectors,
H for the solution of QH = b, and R for b·H.

Let y be the difference of issue counts between the u and v
purchases at the same n. Then W = b·y/(3n). Conservation gives

    Q(y/3) = n b + incoming remainders − final stock differences.

Each source's difference of issues is a signed consecutive
segment of one cyclic door sequence. Subtract its average yᵢ/3
per door. Complete triples cancel. A remaining one or two doors
contribute, when paired with H, one neighbour's deviation from
the mean of the three, up to sign. Each final stock difference
has absolute value at most one. Pair the equation with H to get

    |W − R| ≤ C(H)/n
    C(H) = Σᵢ ( |Hᵢ| + max over doors j of i |Hⱼ − meanᵢ(H)| ).

The numerical solve supplies only a trial integer vector h at
scale T = 10¹⁴. Recompute ρ = ‖Qh − T b‖₁ in integers. With m
the maximum shortest path length to ground and z = h − T H,
Cauchy–Schwarz along a path gives

    ‖z‖∞² ≤ m z·Qz ≤ m ‖z‖∞ ρ.

So η = mρ bounds the error in every entry. The error in b·h
is at most 2η and C(T H) ≤ C(h) + 3 × 6426 η. The integer
checks give C(H) ≤ 46 and floors of 1000 R in table order
(666,661,689,662,666,667,665). Since 46/4096 < 0.012, each
floor f puts W between (f − 12)/1000 and (f + 13)/1000.
Taking square roots with outward integer bounds gives
S(L)/(2 L(16,7)) < 1/24 and the squared ratio below 19/16.
This proves the tail without extrapolating a fitted curve.
