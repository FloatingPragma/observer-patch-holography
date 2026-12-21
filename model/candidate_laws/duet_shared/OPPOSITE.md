# Why was the return through 13 so short?

When observer 0 sends the half, its farthest destination in the
contact graph is 13. When 13 sends, the farthest is 0. In the
[first Duet panel](RANGES.md), the paused face clock at the sender
reads 723 marks on average. The law predicts 878. The discrepancy
calls for a separate experiment. The final law remains open.

## 1 · What is checked

Keep the same Level 0 [Duet](../duet/README.md) release, stop and
reports. In each direction count the face marks at the sender only
while the half is away. Include unsuccessful excursions. End with
the first receipt after the half visits the opposite home. The
[direct scan](opposite.py) counts marks from each face answer and
transfer. It checks the reading from the independently joined
payment stamps on every release.

## 2a · The exact clock distribution

Count one visit for every payment by a home other than the original
sender. The first leg starts one step out, since no time before
departure is charged. On a return to the sender before reaching
the destination, skip the wait there and start again one step out.
The second leg starts at the destination and ends at the sender.

Number the contact distances from the departure end of each leg.
From the [neighbour counts](RANGES.md) the second leg has transient
matrix on distances 0 through 4

$$
Q=\frac13\begin{pmatrix}
0&3&0&0&0\\
1&0&2&0&0\\
0&1&1&1&0\\
0&0&1&1&1\\
0&0&0&2&0
\end{pmatrix}.
$$

For the first leg delete row and column zero and put $1/3$
in the first diagonal entry. This represents the retry. Both
matrices describe nearest-neighbour steps with possible holds.
Positive rates in both directions make them similar by diagonal
rescaling to symmetric matrices. Every row can reach absorption,
so their eigenvalues lie strictly between $-1$ and $1$.

For either matrix $M$ of size $m$, the generating function of
the number of visits before absorption is

$$z^m\det(I-M)/\det(I-zM).$$

Indeed the exit is possible only from the last row. In the
first-to-last entry of the inverse, the tridiagonal cofactor
multiplies the $m-1$ forward entries. The exit step supplies the
last power of $z$. Normalization at $z=1$ fixes the coefficient.

Each visit contributes an independent geometric face count of
mean $f$ given the route. Substitute $z=(1+f(1-t))^{-1}$.
For every eigenvalue $\lambda$ this gives one geometric factor
with mean $f/(1-\lambda)$. Multiply the four and five factors
from the two legs. The mean is 878.3573 and the standard deviation
of one release is about 540 marks. For $n$ releases convolve nine
negative binomial laws through the observed sum.

The [second calculation](opposite.py) propagates visit probabilities
on the 20 individual homes with separate outward and return legs.
It stops after the remaining probability falls below $10^{-16}$
per release. Given the total visits, use the negative binomial
distribution of the total face marks. The two lower tails agree
within $10^{-9}$ on the tested sums.

## 2b · The discrepancy and the check

In 96 Duet releases the senders count 69,395 face marks. The
standard error from the observed spread is 43.08 marks per release.
The predicted standard error is 55.09. The route itself is short,
with 5,472 visits against 6,384 expected. Even on those visits,
the sum of face marks is 2.84 conditional standard deviations low.

Under the declared lottery, the probability of a sum at most
69,395 is .001294. The far endpoint was selected for inspection
after viewing the five distances. This tail describes that endpoint
alone and does not account for selection. The result remains in
the original comparison.
