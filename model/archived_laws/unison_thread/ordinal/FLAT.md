# Which strict orders can one Euclidean 3D chart fit?

[Five tables](README.md) · [Initial test](FLAT_PLAN.md) ·
[Strict splits](flat.json) · [Second test and examples](projection.json)
· [Other opening](transfer.json) · [Joint checks](common.json)

**The 1,275 sources on the first sphere admit one common set
of five target positions on three tables, with source points
chosen independently at each label. The other two tables
exclude every such Euclidean 3D interpretation, even in
isolation.** The three positive fits fail to transfer to
the same addresses on the second sphere.

## 2b · A finite obstruction without fitting any positions

Assume every reported strict inequality requires the same
strict inequality between Euclidean distances to the five
targets. This assumes equal target offsets or an independent
correction for them, unlike the [surface obstruction](PROOF.md).
All source positions are free. No comparison relies on the
numerical value of a distance.

Five points $q_i$ in at most three Euclidean dimensions have
an affine dependence. Choose nonzero $c$ with
$\sum c_i=0$ and $\sum c_i q_i=0$. Choose its sign so that
$Q=\sum c_i |q_i|^2\ge0$. Every source $x$ obeys

$$
 \sum_i c_i |x-q_i|^2=Q .
$$

Normalize the positive weights to sum to one and the
magnitudes of the negatives to sum to one. Let $N$ be
the negative support. If every member of $N$ is strictly
farther than every outsider on one row, the left side
is negative. This excludes that support even when some
of the other coefficients vanish.

There are 30 nonempty proper supports. The [direct
test](flat.py) counts the distinct strict splits on each
table. It resolves 27, 28, 29, 28 and 28 in the order in
the [summary](README.md). Every missing split has
$N=\{i,j\}$. Thus the original test alone leaves all
five tables open.

**Follow-up.** Suppose $j$ is strictly last on a row.
Let $S$ be outsiders strictly before $i$. The total positive
weight of $S$ must be less than $|c_i|$. Otherwise match
$|c_i|$ of that weight to $i$ and all remaining positive
weight to $j$. Each match pairs a nearer positive with a
farther negative, forcing $Q<0$. If another row exchanges
$i,j$ and the two sets of earlier outsiders cover all
three outsiders, the strict bounds imply total positive
weight below $|c_i|+|c_j|=1$. This is impossible.

For the held reply at 140 the only missing direct split
is $N=\{2,4\}$. Home 1 has labels $(166,164,166,168,169)$.
Index 4 is last and index 1 precedes index 2. Home 128 has
$(167,168,169,167,168)$. Index 2 is last and indices 0 and
3 precede index 4. These two rows finish the exclusion.
The [other certificates](projection.json) give all three
missing splits at launch 3. [Tests](test_ordinal.py) check
each strict inequality and coverage of the 30 supports.

## 2a · An exact construction for the other three tables

Take these five [fixed positions](projection.py) in the
order of homes 703, 767, 831, 895 and 959,

$$
 q_0=(1,0,0),\quad q_1=(0,0,1),\quad q_2=(0,1,0),\quad
 q_3=(-4,-1,3),\quad q_4=(0,0,0).
$$

They were chosen from the surviving order constraints.
Here $c=(4,-3,1,1,-3)$ and $Q=28$. For each source,
sort labels ascending, placing smaller coefficients first
inside ties. A **negative prefix sum** of $c$ is necessary
and sufficient for these positions to fit a row.

* If every prefix sum is nonnegative, then every union
  of the initial blocks and a subset of the next tied
  block has nonnegative sum. Sorting a proposed set of
  squared distances within ties cannot change this conclusion.
  Summing by parts gives $\sum c_i |x-q_i|^2\le0$.
* Otherwise take any scores $z_i$ respecting the strict
  comparisons, for example the reported labels.
  Increase all scores after a negative prefix by the
  same sufficiently large amount, preserving every strict
  comparison. This makes $c\cdot z>0$ because the sum
  of the suffix is positive. Put
  $u_i=|q_i|^2-Q z_i/(c\cdot z)$. Since $c\cdot u=0$
  and the points affinely span three dimensions, there
  is an affine function $u_i=\alpha+2x\cdot q_i$.
  Then $|x-q_i|^2=|x|^2+\alpha+Q z_i/(c\cdot z)$,
  which has the required ordering.

The [reader](projection.py) verifies all strict inequalities
on integer numerators of rational squared distances. The
largest coordinate denominators before reduction are 50,
62 and 50 on launches 190, 143 and 189. Multiplying lengths
by one common positive factor changes no ordering. Points
coincident by construction can be separated by tiny
perturbations because every tested gap is strict and finite.
Each source point uses its own row. The construction fits
rankings only and does not assign an independently measured
trajectory to any source.

## The fifth target on a second history

Freeze the three successful launch and wait choices and
the same five target positions before reading the new
comparisons on the known [L3-1513001 delivery](times.json).
[Plan](TRANSFER_PLAN.md) · [Reader](transfer.py)
· [Result](transfer.json)

Hide the fifth label at home 959. Sort the four other
labels by the same convention. If a prefix sum is already
negative, no upper bound follows. Otherwise take the
longest prefix, possibly empty, whose sum is less than
three. The sum of all four is three, so a next entry
exists. The fifth label **must be no later than that
next entry**. Entering later would put coefficient
$-3$ only after prefix sums of at least three, leaving
no negative prefix. The test first forms these bounds
from the four labels alone. It then checks the fifth
and verifies the decision against exact feasibility on
all five labels. [Controls](test_ordinal.py) cover every
weak ranking on five entries.

| Launch | Target wait | Complete | A bound follows | Later than bound | Largest excess |
|---|---:|---:|---:|---:|---:|
| 190 | 0 | 1,275 | 641 | 6 | 2 |
| 143 | 1 | 1,275 | 658 | 7 | 3 |
| 189 | 1 | 1,275 | 643 | 7 | 2 |

At launch 143 home 64 has first four labels
$(169,173,170,171)$. The bound is 169. The fifth is 172.
A single strict contradiction suffices. The counts
share paths and are no independent trials. The records
date opportunities for returns. Reading a physical
pulse out of these contacts would require additional
measurements.

**Could a different quintet fit both histories?** As a
follow-up, for each launch separately combine the first
history's [direct witnesses](flat.json) with the second
history's [rows](times.npy). Allow the source positions
to change freely. The [joint test](common.py) gives 29
direct exclusions and a two-row exclusion of $\{2,4\}$
in each case. For example at 190, home 0 on 1513001 has
$(214,214,215,217,218)$ and home 128 on 1503001 has
$(217,216,218,216,217)$. The earlier outsider sets
$\{0,1\}$ and $\{1,3\}$ cover every outsider.
[All three certificates](common.json) rule out **any**
common five positions at equal offsets in Euclidean
3D, even allowing a different constellation at each
launch. This checks a proposed cross-sphere calibration.
The two universes need not assign the same physical
distances to the same addresses. Variable processing
times, different geometries, and a finite changing
contact network are all still possible.
