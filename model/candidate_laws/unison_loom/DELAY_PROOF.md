# How many coordinates do the decisions need?

**2b · Shared comparison.** The [observations](DELAYS.md) in
each question form a row of twelve decision labels \(y\). Use 45
for no decision through 44 unless a bound explicitly leaves the
upper endpoint open. This page treats the readings as fixed. Its
finite bounds concern this table, the stated calibration and
model class. They carry no population or continuum limit.

[Timing table](delay_readings.json) · [Continuous fits](delay_chart.py) · [Exact ranks](delay_rank.py)
· [Rank certificates](delay_rank.json) · [Order checks](delay_order.py) · [Order certificates](delay_order.json)
· [Lean implications](Delays.lean) · [Tests](test_delay_chart.py)

## Which frame?

Stack the 48 rows into \(Y\). Let \(C_m=I-\mathbf1\mathbf1^t/m\).
For each half of the table compute \(A=C_{24}YC_{12}\) on that
half alone. Join two distinct detectors if the corresponding
entry of \(A^tA\) is positive. No bearing or source label enters.
Each detector has five neighbours and one opposite with no common
neighbour. Every other distinct pair has two common neighbours.

Let \(J\) exchange opposites. Let \(V\) be adjacency minus the
matrix of pairs separated by two edges and \(U=I-J\). Integer
multiplication checks \(U^2=2U,\ V^2=10U,\ UV=2V\). Both matrices
kill the constant. Hence

\[
 G=U+V/\sqrt5,\qquad P=G/4,\qquad P^2=P,\qquad
 \operatorname{tr}P=3.
\]

Adjacency times \(U\) gives \(V\), so adjacency times \(P\)
gives \(\sqrt5 P\), the [slow band](CARRIER.md). Factoring
\(G=NN^t\) gives twelve unit rows with \(N^t N=4I\). The
negative choice before \(V\) gives the other band. The exact
projector comes from the discrete graph. The observed covariance
has additional modes.

A separate calculation skips the graph. Use twice the first
three right singular vectors from 6093 and 7093. After one
orthogonal alignment the mean angular error is 5.65 degrees,
maximum 11.67. Use the training column offsets and choose four
rows of the design with constant column by maximum absolute
determinant. Detectors 3, 7, 9 and 11 predict the remaining
eight on 8093 and 9093 with errors 9.73, 8.91, 8.39 and 6.74
for zero through three learned modes. [Fit details](delay_chart.json)

## Equal period

For one row \(T=\operatorname{mean}(y)\) and \(X=-yN/4\).
The fitted row is \(yH\) for \(H=\mathbf1\mathbf1^t/12+P\).
To bound the squared error, centre each row to get the matrix
\(B=YC_{12}\) and evaluate
\(\|B\|_F^2-\operatorname{tr}(B^t B P)\).
Bracket \(1/\sqrt5\) with adjacent multiples of \(10^{-15}\)
using integer squares. Divide by the entry count.

For any common time per question plus two varying spatial
coefficients with arbitrary detector weights, double centring
leaves rank at most two, even with fixed detector offsets.
For any three varying linear coefficients in total with fixed
offsets, removing the column means alone leaves rank at most
three. These projections cannot increase the residual norm.

For either centred table clear denominators and call its Gram
matrix \(M\). A rank \(d\) fit captures at most the sum of
the top \(d\) eigenvalues. Indeed its row space projects each
eigendirection with weight in \([0,1]\) and their sum is at most
\(d\). In descending order, bound eigenvalue \(i\) above by
\(u_i\) by checking that \(u_i I-M\) has at most \(i-1\)
negative pivots under rational symmetric elimination. Refuse zero
pivots. Subtract the bounds from the trace and restore the units.

| Loop table | Achieved error at most | Time plus two directions, error at least |
|---|---:|---:|
| L2-6093 | 3.795 | 5.396 |
| L2-7093 | 3.351 | 5.124 |
| L2-8093 | 3.030 | 4.863 |
| L2-9093 | 3.692 | 5.236 |
| Pooled | 3.480 | 5.621 |

The pooled lower bound for **any three** varying linear
coordinates is \(\sqrt{365029/27648}>3.633\). Thus four
suffice and are necessary at 3.5 writes root mean square
error in that class. The tighter statement about four uses
the pooled table. Nonlinear screen models remain possible.

**Prediction.** Each diagonal of \(H\) is \(1/3\). Replace one
entry by its fitted value and solve for that entry, giving
\(\frac32\sum_{k\ne j} y_k H_{kj}\). This is the least squares
fit on the remaining eleven because the omitted residual vanishes
in its normal equations. Each error is \(3/2\) of its joint
residual. For loops 386 of 576 predictions are within five
writes. [Separate refits](test_delay_chart.py) check the identity.

## Different detector clocks

Allow an arbitrary nondecreasing calibration per detector shared
across questions and histories. Compare two questions at the **same**
detector. This orders their decisions, without asserting that one
caused the other. If each label is correct to four writes,
a difference of nine or more forces the same strict order of
the uncalibrated predictions.

In \(d\) spatial dimensions each prediction before calibration
has detector row \((1,-n_j)\) in \(d+1\) dimensions. Every
difference between two questions is a linear functional on these
rows. If every strict sign pattern occurs on \(k\) rows then
\(k\le d+1\). Otherwise a nonzero dependence would give zero
when tested against a functional with the signs of its coefficients,
where every nonzero term is positive. The constant signs are
available from the time column alone. [Lean proof](Delays.lean)

Here are all seven nonconstant splits up to reversal on four
detectors, using only resolved comparisons. Row number is twelve
times the zero-based history index plus the corner number in the
[listed order](DELAYS.md). Entries are first row minus second.

| Rows | 1 | 3 | 10 | 11 |
|---|---:|---:|---:|---:|
| 18, 1 | 25 | −13 | −16 | −12 |
| 24, 39 | −12 | 33 | −10 | −11 |
| 34, 8 | 19 | 17 | −21 | −16 |
| 33, 42 | −14 | −9 | 23 | −9 |
| 4, 7 | 16 | −11 | 10 | −16 |
| 33, 27 | −15 | 11 | 9 | −9 |
| 23, 43 | 16 | 11 | 10 | −24 |

Three spatial directions **also suffice** at that tolerance.
The [integer witness](delay_order.json) passes all 7,115
comparisons separated by at least nine, including those against
45. Use cyclic copies of \((0,\pm1,\pm(1+\sqrt5)/2)\),
absorbing the common length into \(X\). The solver proposes
coordinates. The checker verifies every sign of \(a+b\sqrt5\)
by integer comparisons. At each predicted label \(x\) take the
largest observed label minus four among predictions at or below
\(x\) for that detector. This nondecreasing calibration lies
within four of every coded label, since any inversion or tie
spans at most eight. For missing decisions it respects the
corresponding lower bound with the same tolerance.

The resolution matters. Including the capped entries, the widest
gaps supporting every nonconstant split on four, five and six
detectors are 11, 5 and 2. Requiring all five-write differences
to be respected excludes three spatial directions.
For the alternative odds reader all 16 patterns occur on 0, 4,
7 and 9 at gap six, and a three-direction witness passes all
9,156 comparisons at that gap. It includes eleven wrong decisions
and no missing ones. These tolerances were chosen after inspection.

For the [individual histories](delay_single.json), repeat the same
construction with that history's own odds graph. The four-detector
splits have gaps 5, 3, 5 and 4 in history order. Integer witnesses
preserve all gaps of at least 4, 3, 3 and 3 respectively. Thus
the [single-history tolerances](DELAYS.md#can-one-observer-do-this-with-one-history)
permit a three-direction fit and exclude two. The [tests](test_delay_single.py)
check every edge, split, inequality and calibrated residual.

## Opposite pairs

**Independent monotone clocks.** For the same two questions,
both members of one opposite pair place the first later. Both
members of another pair place it earlier. Each pair must sum
to twice the same central label before calibration. These strict
orders would force the difference between the two central labels
to have both signs. This argument works for any dimension with
the specified opposite pairs. Apply the order lemma separately
to each detector, then the [reversed pairs lemma](Delays.lean).

| Reader | Row | First opposite pair | Second opposite pair |
|---|---:|---|---|
| Primary | 10 | (1, 2) read 43, 30 | (5, 6) read 32, 20 |
| Primary | 39 | (1, 2) read 32, 21 | (5, 6) read 40, 28 |
| Odds | 46 | (0, 3) read 18, 32 | (1, 2) read 26, 11 |
| Odds | 10 | (0, 3) read 14, 25 | (1, 2) read 32, 22 |

The minimum gaps are eight and four respectively. Thus any
uniform allowance smaller than four or two writes respectively
fails. The primary witness at gap nine and the tighter odds
witness at gap five (9,785 comparisons) attain those bounds
using the nondecreasing functions above. The lower bounds use
only resolved decisions. The upper bounds use the entire capped
tables. Clocks must stay fixed between preparations. This is a
statement about timing error for the measured decision rule.

**One common clock.** For question 10 in the first history,
the sorted pairs (20, 32) and (30, 43) have component gaps
of ten and eleven. With less than five writes of error on
each reading a common strictly increasing map preserves both
inequalities. This excludes equal pair sums.

For two opposite bearings the mean in conformal labels must be
\(T\). Invert that mean into writes to get

\[
 M_g(a,b)=-\log((e^{-ga}+e^{-gb})/2)/g,\qquad M_0=(a+b)/2.
\]

This mean is increasing and a common shift of both readings shifts
the mean equally. Allow a missing label to take any value from 45
upward. The upper endpoint with one missing value and finite
partner \(a\) is \(a+\log(2)/g\) for \(g>0\), infinite otherwise.
Two missing values have no upper limit. For each question half
the positive excess of the greatest lower endpoint over the least
upper endpoint is a necessary uniform tolerance. Take the maximum
over questions. Equal pair means would be only a necessary test
of the full projection. [Calculation](delay_clock.py) · [Bounds](delay_clock.json)

## Reproduce

From the repository root with the model dependencies and the
committed records, run

```sh
for step in readings chart rank order single clock future
do
  python -B -m "model.candidate_laws.unison_loom.delay_$step"
done
python -m pytest -q model/candidate_laws/unison_loom/test_delay_*.py
cd Lean
lake env lean ../model/candidate_laws/unison_loom/Delays.lean
```

The linear programme can return different valid witnesses.
The tests verify the comparisons on the saved coordinates.
Lean proves the finite implications for independence, monotone
order, the opposite-pair obstruction and omission algebra.
The recorded values, arithmetic certificates and calibration
checks are separate.
