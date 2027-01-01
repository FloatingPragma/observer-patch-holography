# When can two observers use the same three directions?

**2a and 2b · Bounded Level 202, seed 1477, q97.** Observers
18 and 9 used their own receipts from four neighbours to predict
nine other measurements on each of three preparations. **All 27
work predictions passed.** A second test kept the outside issue
counts fixed and changed the order of the news. Two observers
farther away could tell the difference. The [clock comparison](CLOCKS.md)
shows exactly which information survives.

## A survey from two books

Keep the [original release](../README.md) from 7. The first
arrival at 18 gives the following pair of local credit readings.
The second number is the credit in 9's book at the experimental
cut. The laboratory supplies that cut, the copies and the end
of each purchase.

| Source grants at 5, 12, 25, 35, 27 | 18 | 9 | Contact at 18 |
|---|---:|---:|---|
| 3,3,0,0,0 | 54 | 30 | 7 |
| 4,1,1,0,0 | 56 | 31 | 35 |
| 4,0,1,0,1 | 54 | 30 | 7 |

Buy 4,320 extra units separately at 7, 35, 20 and 2. At each
outside door count incoming payments less outgoing payments,
relative to clearing the same cut without the extra grant.
Observer 18 reads the first two columns and 9 the last two.
The table is identical on all three preparations.

| Buyer | 7 | 35 | 20 | 2 |
|---|---:|---:|---:|---:|
| 7 | 1481 | −606 | −352 | −523 |
| 35 | −767 | 1524 | −128 | −629 |
| 20 | −631 | −129 | 1523 | −763 |
| 2 | −526 | −353 | −604 | 1483 |

The internal exchange cancels. Both readers end with the same
holdings as on the blank, so each row sums to zero. The upper
left three by three determinant is 2,282,858,262. The two books
together have three independent responses where [18 alone](../LOCAL.md)
had two. This is a dimension of this instrument.

The two readers also count incoming payments separately.
For each outside buyer replace the issues of each outside home
by three times its deliveries to the adjoining reader. In the
[four-count squared range](../RADIAL.md) the cyclic doors bound
each endpoint error by two. All 18 outside comparisons agreed
within three counts in 12,960. The two readers can therefore
construct a tetrahedron from the six estimated squared ranges.

## What the interior purchases must add

Use the [limiting work calculation](../PATCH.md) with
$v_i=L^{-1/2}e_i$. Write $P$ for the four outside vectors in
order 7, 35, 20, 2. Use columns. The two interior averages are

$$
 p_{18}=P(3,3,1,1)^T/8,\qquad p_9=P(1,1,3,3)^T/8 .
$$

Indeed put $V=(v_{18},v_9)$ and $E=(e_{18},e_9)$. The two
interior door equations give

$$
 V-(p_{18},p_9)=L^{1/2}E A^{-1},\quad
 A=E^TLE=\begin{pmatrix}3&-1\\-1&3\end{pmatrix}.
$$

Each residual has zero inner product with **every** outside
$v_i$. Its effect on the limiting response to every outside
buyer vanishes. The residual Gram matrix is
$A^{-1}=\left(\begin{smallmatrix}3&1\\1&3\end{smallmatrix}\right)/8$.
Thus add 3/8 to any squared range from an interior home to an
outside one, and 1/2 between the two interior homes. These
numbers use the two registered contacts and cyclic service.
No range was used to choose them.

Apply this prediction to the finite tetrahedron before opening
either interior purchase. The [registered tolerance](PLAN.md)
was 24 counts. The largest miss was **65/64 of one count**.
Without the additions all 27 predictions fail. For example
the two readers predict 8,933.0625 on the first preparation
and 8,933.25 on the second for the 18 to 9 comparison. Both
give 8,933. The routed control repeats the first.

## Which angles can they share?

On the first preparation the angle at 18 between contacts 7
and 9 is 116.356° on the outside construction and 78.140° on
the full purchase data. For 35 and 9 on the second preparation
the corresponding angles are 110.332° and 75.514°. A rotation
cannot reconcile the two readings. The additional purchases
distinguish these constructions **as work instruments**.
An optical angle still needs an independent direction standard.

Even moving all six points cannot fit all the paid ranges in
a flat three-dimensional chart. Form the five by five Gram
matrix relative to 9 by the cosine rule. If every squared
range moves by at most 24 counts, each Gram entry moves by at
most 36 and the operator norm by at most 180. The [rational
reader](read.py) verifies positive definiteness after subtracting
180 times the identity on each preparation. A Euclidean fit thus
needs five dimensions for these six points. This leaves curved
descriptions, other range instruments and a three-dimensional
description with separate local costs open.

Run **python3 -IBS read.py** here for the [survey](books.json.gz).
The [clock comparison](CLOCKS.md) gives the remaining replays.
