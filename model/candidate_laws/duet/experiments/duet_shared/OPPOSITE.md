# Why was the return through 13 so short?

When observer 0 sends the half, its farthest destination in the
contact graph is 13. When 13 sends, the farthest is 0. In the
[first Duet panel](RANGES.md), the paused face clock at the sender
reads 723 marks on average. The law predicts 878. The discrepancy
calls for a separate experiment. The final law remains open.

## 1 · What is checked

Keep the same Level 0 [Duet](../../README.md) release, stop and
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

### Independent repetition

The short return does **not** recur. The separate repeat uses
128 Duet releases with the same preparation, cut, forecast and
alternation of 0 and 13 as sender. It keeps every release.
The farthest destination was fixed as the primary comparison
before drawing these seeds.

| Opposite return | First panel | Repeat |
| --- | ---: | ---: |
| Number of releases | 96 | 128 |
| Paused face marks | 69,395 | 120,875 |
| Mean ± sample SE | 722.86 ± 43.08 | 944.34 ± 51.01 |
| Predicted mean ± predicted SE | 878.36 ± 55.09 | 878.36 ± 47.71 |
| Visits observed and expected | 5,472 and 6,384 | 9,052 and 8,512 |
| Face error in conditional standard deviations | −2.84 | +1.01 |
| Probability of this sum or less | .001294 | .914006 |
| Probability of this sum or more | .998707 | .086019 |

Both components move in the other direction. The repeat gives no
evidence of a systematic shortening at the opposite home. It does
not explain why the first panel was short. The two samples remain
separate.

| Contact distance | Paused | Continuous | Visit before first return |
| --- | ---: | ---: | ---: |
| 1 | 431 ± 30 | 442 ± 30 | .527 ± .004 |
| 2 | 647 ± 29 | 669 ± 30 | .368 ± .005 |
| 3 | 777 ± 30 | 806 ± 30 | .306 ± .006 |
| 4 | 862 ± 35 | 895 ± 36 | .283 ± .007 |
| 5 | 944 ± 51 | 984 ± 54 | .276 ± .008 |

Use the [same endpoint calibration](RANGES.md#what-the-releases-show)
within the repeat alone. The mean interior error is $-54\pm31$ for
contact resistance, $22\pm25$ for the round chart with $K$ near
.7082 and $93\pm22$ for the chart at $K=1$. The relative sample
errors change with the far endpoint. A small fitted error on one
sample cannot establish a geometry. The exact inequality about
constant speed concerns the means under the law.

### Replay

Use the [original files](RANGES.md#replay) in their common parent.
From the repository root, replace `ROOT` with that parent. The first
command requires a fresh `replicate` subdirectory name. The next
two commands check and read the records without new draws.

~~~sh
python -m model.candidate_laws.duet.experiments.duet_shared.opposite ROOT run
python -m model.candidate_laws.duet.experiments.duet_shared.opposite ROOT verify
python -m model.candidate_laws.duet.experiments.duet_shared.opposite ROOT score
~~~

The 4,329,173 comparisons use seeds 261020000 through 261020127.
The repeat manifest has SHA-256
`a112ffd77580739d8a129230b28734866cb3bd955677f4cda8a39e08bf5fb890`.
