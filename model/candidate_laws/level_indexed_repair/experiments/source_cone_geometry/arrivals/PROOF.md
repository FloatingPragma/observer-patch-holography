# Why five exact arrival dates can decide the flat model

Use the [measured tables](README.md) with one unit of distance per unit
of time. Under the tested hypothesis the five readings of receiver h are

\[
T_{hi}=b_h+t_i+\|x_h-s_i\|.
\]

Here \(b_h\) is arbitrary, \(x_h\) is constant over the five arrivals,
and source i emits once at position \(s_i\) and date \(t_i\).
A common rate and signal speed are absorbed in the length unit.
Any constant shift per source or per receiver is already allowed.
A delay depending on both source and receiver can change the test.

## Three witnesses suffice once four reference positions are independent

**Why some four must be independent when all 32 patterns occur.**
Suppose the five source positions lie in a plane. Allow arbitrary
receiver positions in space. Then the five vectors
\((1,t_i,s_i)\) have rank at most four. Choose nonzero coefficients
\(a_i\) of a dependence. The expression

\[
\sum_i a_i\big((t-t_i)^2-\|x-s_i\|^2\big)
\]

is constant in the event \((t,x)\). All singleton cuts force the
sources to be pairwise causally unrelated. Otherwise receiving the
later source also gives the earlier one. At any nonempty cut, a missing
source is therefore strictly spacelike to the cut. A source in its
future would follow a present source. Take the cuts displaying exactly
the positive and exactly the negative coefficients. Both sets are
nonempty since the coefficients sum to zero. The first expression
is strictly positive at one cut and strictly negative at the other,
a contradiction. This extends the [incidence argument](../README.md)
to arbitrary receiver heights above a candidate source plane.

**Why four independent references allow at most two fifth dates.**
Translate one of the four to the spatial origin. Write \(r=\|x\|\).
Subtract its arrival date from each of the other three and subtract the
corresponding emission difference, giving \(q_i\). Then

\[
2s_i\cdot x + 2 q_i r = \|s_i\|^2-q_i^2 .
\]

Independent \(s_i\) give \(x=A+Br\) for the same A and B at every
receiver with those relative dates. Thus \(\|A+Br\|^2-r^2=0\).
An identically zero polynomial would give \(A=0,\ \|B\|=1\),
\(\|s_i\|^2=q_i^2\) and \(s_i\cdot B=-q_i\). Equality in
Cauchy–Schwarz makes every \(s_i\) parallel to B. Independence
excludes this. Two possible r values give at most two possible x
values and hence at most two fifth dates relative to the reference.

On the published opening the following [witnesses](check.py) agree
on all four relative reference dates in each row. Subtract the first
retained source date in the column order of the [example](README.md).

| Omitted source | Receivers | Omitted dates in returns |
|---|---|---|
| 1078 | 352, 262, 387 | 1, 4, 6 |
| 104 | 695, 2, 989 | −7, −3, 1 |
| 1716 | 146, 688, 1015 | 1, 2, 3 |
| 2374 | 1425, 190, 212 | −5, 0, 6 |
| 898 | 736, 93, 1025 | −5, 0, 5 |

Whichever four are independent, their three witnesses contradict
the bound. Holding those four relative readings exact, at least one
fifth-date error is at least half the minimum spacing in that row.
This bound does not cover simultaneous changes to the references.
The exact-time test does not exclude arrival at some unknown point
inside a detector bin.

## A second proof that also works with missing incidence patterns

Subtract the first date from the other four. Call the resulting vector z.
As above, \(q_i=z_i-(t_i-t_0)\), and let \(s_0=0\).
Choose axes spanning the source positions with dimension \(d\le3\).
Put these four source rows in S. Write \(b_i=\|s_i\|^2-q_i^2\).
Every receiver must satisfy \(2Sx+2qr=b\), using the projection
of x onto those axes and r its full distance from the origin.

* For \(d\le2\), the \(d+2\) columns of \([S,q,b]\) are dependent.
  Take d independent rows of S and any two remaining rows i and j.
  The corresponding determinant is a nonzero polynomial of degree
  at most three. Its coefficient of \(q_i q_j^2\) is up to sign the
  chosen nonzero minor of S, including the empty minor for \(d=0\).
* For \(d=3\), write \(D=\det[S,q]\). Replace each column successively
  by b to obtain \(N_1,N_2,N_3,R\). Multiplying by the adjugate gives
  \(N_i=2Dx_i\) and \(R=2Dr\), even at a singular matrix. Therefore
  \(\sum_i N_i^2-R^2=0\). The degrees are at most three for \(N_i\)
  and two for R. A nonzero two-column minor of S occurs up to sign
  as a coefficient of \(q_j^2 q_k\) in one of the cubic parts, using
  the two complementary rows. The sum of squares of the cubic parts
  is nonzero over the reals. The polynomial has degree six.

Translation from q to z preserves nonvanishing. Thus **one nonzero
polynomial of degree at most six** must vanish on the entire table.
The 210 monomials of degree zero through six in four variables have
evaluation rank 210 modulo 1009 on each measured table. A nonzero
integer minor modulo a prime is nonzero over the reals. This rules
out the polynomial for arbitrary real positions, offsets and emission
times. A separate calculation below bounds the effect of noisy dates.

## How much timing error does the exclusion allow?

The preceding argument treats the dates as exact. The [integer
certificate](error.py) also permits independent errors at every single
date, including the references. For the original 2,336 receivers it
excludes every fit with all five errors at most **1/78 of a return**
per receiver. The bound is sufficient. It does not estimate the
precision of a physical instrument.

| Seed | Placement | Priority | K on returns | K on credits |
|---|---:|---|---:|---:|
| 1477 | 1 | either | 13 | 4 |
| 31091 | 1 | ordinary | 14 | 5 |
| 31091 | 2 | ordinary | 45 | 10 |

For each row, let the norm of a polynomial P be the Euclidean norm of
its evaluations across all receivers in the corresponding table. For
all nonzero polynomials of degree at most six the certificate verifies

\[
 \sum_{j=1}^4\|\partial_j P\|^2 < K^2 \|P\|^2.
\]

Use one monomial per column. Form the matrix of the right side minus
the left side using integer moments through degree twelve. The checker
multiplies by \(2^{80}\), then proves positive definiteness by Schur
complements. With positive pivot a and column b, subtract the entrywise
floor of \(bb^T/a\) plus \(mI\) on the remaining m rows. This subtracts
at least the exact matrix in quadratic form order. Indeed the rounding
remainders have entries in \([0,1)\), so their operator norm is at most
m. Positive pivots to the end certify the original matrix.

If each date moves by at most \(1/(6K)\), each arrival difference moves
by at most \(1/(3K)\). Each row's perturbation thus has Euclidean norm
at most \(2/(3K)\). Apply the derivative bound successively to each
ordered partial derivative. The sum of the squared norms of all order r
derivatives is at most \(K^{2r}\|P\|^2\). Cauchy–Schwarz at each receiver
and the finite Taylor expansion bound the change of the evaluation vector
by

\[
 \sum_{r=1}^6 \frac{(2/3)^r}{r!} \|P\| < \|P\|.
\]

Hence a nonzero polynomial cannot vanish on every perturbed row. The
bound leaves larger errors, such as a substantial part of an intake,
unresolved. It applies to the reported five-date tables with the same
source identities and detector enrollment.

## Controls and sharpness

For a control on the polynomial calculation, the checker uses five
distinct anchors spanning three coordinates, their squared range
equations and arbitrary launch dates in the same prime field. These
219 algebraic examples give rank 209. A separate real control with a
delayed copy of source zero gives rank 84.

In fact **any finite table of k differences fits in k spatial
coordinates** for \(k=3,4\). Emit simultaneously from 0 and
\(Le_i\), with L positive and at least four times the largest absolute
difference. For each row z set

\[
x_i(r)=(L^2-z_i^2-2rz_i)/(2L).
\]

At \(r=L/2\) each component is at least \(11L/32\), so the norm
exceeds r even for three coordinates. At \(r=3L\) each absolute
component is at most \(5L/4\), so the norm is less than r even for
four coordinates. Some intermediate r gives \(\|x\|=r\). Now all
\(r+z_i\) are positive and equal the required distances to \(Le_i\).
Choose the receiver's clock origin to recover its first date.
The checker verifies both endpoint inequalities for every row and
all choices of four sources.

Thus five sources are necessary for this exclusion with free receiver
positions and clock origins. Four spatial coordinates always suffice
for this limited fitting problem. That fact alone has no power to
identify the dimensionality of the observers’ physical world.
