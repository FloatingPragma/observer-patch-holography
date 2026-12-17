# What the interchange measures

[Readings and controls](README.md) · [Junction design](READOUT.md) · [Extended design](FORK.md)

## Source of the openings

**1 · Registration.** Use the [primary and observer names](PLAN.md).
The [registration](source.py) checks the receipt and local report
digests. For each required final reading include its last contact,
and recursively the earlier contacts at both ends. This closes the
past because the primary reads both previous stocks and writes both
successors. It gives 23 contacts for the junction and 24 for the
extended survey. Every outer neighbour is required double. The
subsequent release fixes the exterior.

For equal loads keep the two labels. For a difference of one, use the
two placements with equal weight. For a difference of two, use the
neutral and negative singles in either order. The extra collar answer
sums out of these probabilities. Follow initial singles by their
addresses. Drop a history as soon as the last contact of a required
home gives the wrong load. Summing the retained weights gives the
following exact outcomes in the order of the two apparatus lists.
Add 1597150000 to each entry.

| Apparatus | Origins of the six or four final singles | Weight |
|---|---|---:|
| 785,1106,796,787 | 1106,1107,799,787 | 6/32768 |
| 785,1106,796,787 | 1106,1107,1113,787 | 1/32768 |
| 790,796,785,1106,1118,787 | 1113,799,1106,1107,1119,787 | 3/32768 |

All letters in a row come from distinct initial singles. The first
link runs from 785 to 1106. Its reading changes from zero by the
charge at 785 less the charge of a double, giving q(785)+3 in thirds.
All other internal links stay zero. These statements follow for
every accepted placement. Independently enumerate the addressed
odd-total bits for the load guard, fill in sharp letters and compare
both copies of every link in shot zero. The [checks](test_openings.py)
also compare the accepted shots with the [Collider](openings.mjs).
The weights describe the declared random draws. The finite addressed
blocks have their own measured frequencies.

## Exchange on the four-station junction

**2a · Detector rule.** Use the [prefix and marks](READOUT.md).
The prefix visits each earlier leaf once. Keeping the same charge
on a visited leaf excludes any change of charge there during that
visit. In a sector of fixed swap parity of two positive colours,
an equal-positive visit contributes 1 or −i apart from the electric
phase. This follows by exponentiating (π/4)(I−S) on S = ±1.
Transport across the other positive contributes the corresponding
ordering sign. All the questions commute with simultaneous relabelling
of the positive colours. The symmetric and antisymmetric parts evolve
separately. A charge-only probability is their convex combination.
Equivalently, follow the two positive positions in sorted order.
A path permutes their labels by either the identity or the swap, so
the cross term between opposite parities vanishes under the final
sum over colours. Prefix acceptance has the same weight for both.

Write 1 for a contact changing the negative bit at its leaf and 0
for any other contact. Following the two occupied places through
ABCABC gives exactly four returning strings.

| Changes | Leaves with a changed bit at three | Interchanges negatives |
|---|---|---|
| 000000 | none | no |
| 100100 | A | no |
| 001001 | C | no |
| 111111 | ABC | yes |

A mark removes a cross term exactly when a marked bit differs.
Thus p(empty)−p(B) retains just the three cross terms with the
last history. Subtracting twice each of p(A)−p(AB) and p(C)−p(BC)
reverses the signs of its terms with the A and C histories.

On unequal charges the two-state generator has diagonal entries
g+a, g+b and off-diagonal −g, where g = π/4 and a,b are the two
electric prices. Subtract its mean. The square of the remaining
matrix is (g²+(a−b)²/4)I. Exponentiating gives the two coefficients
in [amplitude.py](amplitude.py). Sum amplitudes at identical final
words, fields and answers before squaring. Keeping the sign of the
other two singles arbitrary, [interval evaluation](test_reader.py)
over the six negative position pairs and four background charge
patterns gives W above 0.0054 jointly and above 0.0107 conditional
on prefix success. Both bounds extend by convexity.

Changing the sign each time a negative hops over the other in the
chosen order multiplies only the last returning history by −1.
Every hop changes the sorting parity precisely on such a crossing.
Changing the order contributes a basis sign at each endpoint. In
a return these signs cancel. W reverses. A separate control assigns
a further −i when two negatives meet on the active link. At each
opening a linear combination of the eight settings separates this
control from the ordinary interval of mixtures by over 0.006 after
division by the sum of absolute coefficients. Marking all three
leaves removes every term between the four histories. Recording
each individual contact gives the same return probability.

**Prepared results.** In 262144 fresh attempts 59 open and ten have
two negatives. Their ordinary W ranges from 0.03241 to 0.10132.
Keep the three exploratory openings separate. For all thirteen
preparations under each of three laws, intersect the nine early
frequency intervals with each line segment of possible colour
weights. The [reader](reader.py) keeps a single law in each case.
The surviving interval covers all 624 held rates at counts 7, 11,
17 and 31 with sampling error. All swaps of two later detectors fail.
There are 975 rates of 2³⁰ copies each. With budget 1024 the
simultaneous allowance below is less than 0.00008227 per rate.
The joint W allowance is ten times this.

## The two-end experiment

**2a · Which paths can contribute?** Use the [six stations](README.md)
and write a pair ij to trace the two starting ends in order. These
tags are for counting contributions only. The repeated contact sets
are {23}, {21,34}, {25,01}. They follow from sealed priority and
the requirement that a later visit to a shared end waits. At each
active link with exactly one negative, branch into stay and move.
At zero or two keep the negative positions. The [enumeration](test_fork.py)
has the following consequences.

* At eight the terminal pair {2,5} has four histories. The pair at
  four is 14 or 13 for assignment 52 and 02 or 12 for assignment 25.
  Marking station 2 at four distinguishes the two assignments.
* Eleven is the first return allowing interchange. Of 67 returning
  negative histories, exactly two end in 40. They are

```text
count    1   2   3   4   5   6   7   8   9  10  11
         04  04  14  14  23  53  52  51  20  30  40
         04  03  13  13  23  53  52  51  20  30  40
```

Among returns with a negative at 5 at six, the partner is at 0, 1
or 3. Exactly the last answer selects those two histories.
Each visits 0,1,2,3,4 in one direction and the reverse on the
other leg. Reading the partner separates these amplitudes from all
other contributions to that event.

**2b · Sign with a quantum reference.** Attach a unit phase z to a hop
2 to 5 when the other negative is at 3 or 4. Use its conjugate on
the reverse hop. Every other link joins consecutive stations in this
order. For z = −1 this implements the sorting sign. For the selected
joint event the two interchanging paths carry z once. All the others
carry power zero. This also follows by keeping the integer exponent
through each step in [fork.py](fork.py). The Collider
[calculation](fork.mjs) uses the complex phase directly. For a
disjoint set it undoes each individual gate's price on the other
links, then charges each unused link once.

Let A and B be the amplitude maps for the interchanging and the
other paths at z = 1. Their rows are indexed by the final word,
links and retained answers, with the partner answer left out. A
record of station 0 at three, when used, is a row index. Their
columns range over the 256 input words with the prescribed opening
fields. A copy with input vector v contributes

    without partner    ‖(zA+B)v‖²
    with partner       ‖Av‖² + ‖Bv‖²
    partner negative   ‖Av‖².

For z = 1 the difference is the quadratic form of H = A†B+B†A.
Changing z to −1 negates it. For the uncorrected test its diagonal
exceeds 0.000398 and that of A†A exceeds 0.000908. Coherence can
reverse the first sign. Write interior letters in station order
1,2,3,5. The supplied normalized vector

    (|1112⟩ − (1+i)|1121⟩ − |1211⟩)/2

gives −0.00010700 before the extra record and +0.00192854 with it.

For the corrected test split by the conserved multiset and the
neutral bits at stations 1 and 5. Their opening fields vanish on
incident links. Conservation of charge minus outward flux fixes
these two bits from the final state. Distinct blocks therefore
have orthogonal output support. Stations 2 and 3 can share the same
invariants even when their initial charges differ. Keep these
coherences. There are 79 blocks. Simultaneous permutations of the
three positive colours reduce them to 25 types by sorting their
multiplicities. [Complex ball arithmetic](coherence.py) builds the
matrix on each type and verifies every successive positive pivot
of H−0.000852 I by Hermitian elimination at 144 bits. The bound
passes to arbitrary density matrices, also after tracing out a
reference. This proof assumes the stated relation between letters
and opening fields even on a superposition.

## Inferring a phase and predicting other questions

Keep the sharp-input restriction for this inference. The 256 words
give 51 classes under colour relabelling. Through seven, all paths
to a common word and field have the same phase exponent. Omitting
any one station leaves the early probability tables separated by
more than 0.000623 in maximum norm. Compare the entire visible table.
The reader rejects ambiguous and incompatible matches.

Let P(j) be the rate at eight with marks given by bits 1,2,4 for
the questions at two, three and four in the [design](FORK.md).
The four differences P(j)−P(j+4) for j below four consist exactly
of terms between the two assignments. They are R times the vector
of real and imaginary parts of z. The [calculation](fork.py) checks
the powers and the margin RᵀR > 0.0013² I by the two principal
minors, for all 51 classes. The second difference is below −0.00315
at z = 1. The least-squares inverse has error at most 4ε divided
by the smaller singular value. Normalizing adds at most the change
of length. Keep the resulting chord radius ρ. A later probability
of the form Re Σ cₖ zᵏ changes by at most ρ Σ k |cₖ| by telescoping.
Add the later sampling allowance separately.

For N copies and a budget B of binary rates use

    ε = sqrt(log(2B/0.001)/(2N)) + 6 × 10⁻¹¹.

Hoeffding's inequality and a union bound give this simultaneous
allowance. The last term covers rounding probabilities to ten
decimal places and the checked numerical discrepancy. The two
experiments have separate budgets. The route uses 327 × 69 rates
within B = 65536. The proof of the operator inequality uses no
sampling. The count certificates test ideal simulation precision
and a declared family of release alternatives.

## Survey from seven first histories

**1 · A finite spatial claim.** In [the survey](test_route.py)
the seven [receivers](../receivers/README.md) give the first counts
of 790,796,785,787. Keep their mutual calibration and withhold each
target column in turn. At a nearby receiver the two enrolled balls
of radius two meet every shortest walk of length at most four.
Their minimum joined length gives the omitted count. At a distant
receiver use just the other six counts and the calibrated anchors
of each published lift. In the box about observer 0 impose maximum
absolute coordinate difference equal to the count, attained in the
positive direction toward the origin for the nearby panel and the
opposite direction for the distant panel. Impose distance one
along 790 to 796 to 785 to 787. These additional comparisons are
the enrolled links.

In both integer lifts the three joint solutions give the same four
omitted counts. Relative to observer 0 the rows for the guide are

    790     0   2   2   0
    796    −1   1   3   1
    785     0   0   2   2
    1106    1  −1   1   1.

The determinant is −8. Thus every common linear projection of rank
three keeps the guide three-dimensional on these lifts. The side
station has coordinates (−1,v,3,3) with v = −1,0,1. Its ambiguity
leaves the end-to-end conclusion intact. The four-station junction
alone lies in a plane in all 28 published views. The survey answers
a question about selected first histories and a specified family of
reconstructions. Proper angles, a metric outside this family and
unguided particle motion remain separate measurements.
