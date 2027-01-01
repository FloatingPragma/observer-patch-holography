# A work survey predicts which branches answer observer 0

**2a and 2b · Level 2 apertures · OPH-15 and OW-26.** Six bilateral
work readings give the two return fractions at 0. The prediction
uses only those readings and the tree relation below. All **36
counts** agreed on fresh continuations. In the eight-home bank the
same fractions give the entropy costs of crossing either branch.

[Original entries](ENTRIES.md) · [Purchased ranges](mixed.json.gz)
· [Shorter feeder](mixed_short.json.gz) · [Fresh journals](mixed_forward.json.gz)
· [Reader](mixed.py) · [Native purchases](mixed_native.py)

## What 0 hears after the survey

Start with the cleared [10,800-unit deposit](ENTRIES.md). Preserve
every worker, the journal prefixes and their plus labels. Survey
on independent copies. On an untouched copy give 7 a unit, let
it clear and repeat for **219 grants** in all. Observer 0 counts
its own first 72 issues, 24 per door. After each issue to 33 or
65, look at the payer of the next receipt. A reply comes from
that same neighbour. Otherwise the next receipt comes from 7.

| Preparation | Survey budget per buyer | From 33 per 24 | From 65 per 24 |
|---|---:|---:|---:|
| Original eight homes | 2,521 | 9 | 8 |
| Remove 12, deposit at 25 | 963 | 9 | 8 |
| Remove 38, deposit at 12 | 966 | 8 | 8 |

Each row covers seeds 1477, 1901 and 2026 at both inlet priorities.
Both traversals of independent work agree. Every trial includes
a receipt after the last tested launch. At least 219 issues at 7
give at least 73 payments to 0. The answer counts were specified
before running these follow-ups. The older [cycle](ENTRIES.md)
already gave the full-bank prices. Those counts were known when
choosing the comparison.

Separately, the ratios match 0's earlier intake counts in **96**
complete blocks of 24 turns after the first block (18, 60 and
18 by row). These retrospective counts use all receipts in each
block. Only the new serial experiment scores the next payer
individually. The shorter feeder can give double receipts at 7.

## Which section predicts the answers?

On separate copies each of 0, 7, 33 and 65 spends the same budget
$q$. Count issues $N_{ij}$ at $i$ when $j$ pays. Use the
[work ruler](../../../../../work_area/README.md) to form six
squared distances and the Gram matrix of the three spokes from 0.
For $i,j\in\{7,33,65\}$ the spoke vectors are $v_i$.

$$
d_{ij}^2=\frac{N_{ii}+N_{jj}-N_{ij}-N_{ji}}{3q},
\qquad C_{ij}=v_i\cdot v_j
=\tfrac12(d_{0i}^2+d_{0j}^2-d_{ij}^2).
$$

Use the two parallelograms that share spoke $i$. Take the inner
product of their oriented areas and divide by the dot product
of the remaining spokes. The prediction for a passive branch is

$$
r_i=\frac{(v_i\wedge v_j)\cdot(v_i\wedge v_k)}{C_{jk}}
=C_{ii}-\frac{C_{ij}C_{ik}}{C_{jk}}.
$$

This is a mixed area measurement in work units. Both the labels
and the cross terms matter. The normalization is the one in the
work ruler. For the original bank the measured matrix in order
7, 33, 65 is

$$
 C=\frac{1}{2521}
 \begin{pmatrix}
 1467&510&544\\510&1461&550\\544&550&1427
 \end{pmatrix}.
$$

It returns $21/55,3/8,1/3$. Removing 12 changes the first number
to $8/21$. During the original deposit the feeder actively drives
7, so its incoming traffic cannot serve as a passive reply test.

## Why the same readings determine an entropy cost

Every full-budget purchase restores all stocks at the working homes
and completes whole door turns. Thus $M=N/(3q)$ on the purchased
columns solves $(3I-T)M=I$ there, with $T$ the adjacency of the
working tree. Each turn issues once per door. The matrix is positive
definite by summing squared differences on working bonds and squared
values on collector outlets. The budgets clear the denominators of
the four solution columns. Closure is checked separately on the books.

Eliminate the branches beyond the three neighbours. As in the
[nested fork calculation](SECTIONS.md), the remaining diagonal
at neighbour $i$ is $1/p_i$, where $p_i=1/(3-\sum p_{\rm child})$
and a terminal worker gives $1/3$. With $m=(3-\sum_i p_i)^{-1}$,
block inversion and subtraction at 0 give

$$
 C_{ij}=\delta_{ij}p_i+m(1-p_i)(1-p_j).
$$

Consequently the mixed area ratio recovers $r_i=p_i$ exactly.
The common contribution through 0 cancels even when the entire
feeder stays connected. At 65 each three visits give one reply.
With 38 present the last doors of 33 and 38 cannot point at each
other after clearance. On each of the eight remaining pairs the
replay checks that eight visits restore both doors and return three
payments. Without 38, 33 also returns one per three visits.

On the original 141-entry census the [completion count](ENTRIES.md#predicting-the-exterior-count-from-returns)
multiplies by $1-p_i$ for a last door pointing into the branch.
Thus the survey predicts $24(1-r_i)=15,16$ completions per inside
pair and costs $-\ln(1-r_i)=\ln(8/5),\ln(3/2)$ relative to the
inside door. The geometric reader never consumes the return counts.
A branch response alone cannot establish complete sampling. Without
38 a single drive visits only 18 of 54 lists.

**Control and scope.** With one fewer unit per buyer, whole-turn
closure fails for the survey, and both exact ratios miss on all
18 openings. The 144 purchases including controls contain 638,186
payments. The observations establish an independent work geometry
for two entropy prices on this tree. They do not identify proper
boundary area at fixed volume, physical stress or free acceleration.

Run `python3 -IBS mixed.py` to check the original records, purchases
and forward trials. With simulator dependencies, `python -IB mixed_native.py`
reproduces the three new archives.
