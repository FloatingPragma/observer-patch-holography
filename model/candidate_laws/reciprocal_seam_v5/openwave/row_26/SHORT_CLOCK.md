# How many repeated releases does U need to recover the start?

**2a · One binary question at seven consecutive visits.** U can
distinguish eight possible starts with **32,768** independent releases
if the preparation is any classical mixture of the five tested
programmes. For unknown mixtures of all 36 source and probe commands,
**524,288** suffice. The same histogram predicts two withheld readings
at T. The smaller budgets trade generality and precision for fewer
trials than the [full block reconstruction](VISIT_STRINGS.md).

**2b · A counted offset.** Match U's CU and T's TH after UT, with a
fixed but undisclosed offset from launch. The test requires that matching
and a calibrated release. It establishes no rate per proper second.

[Calculation](short_clock.py) · [Integer scores and counts](short_clock.json) ·
[Exact certificate and shorter controls](test_short_clock.py)

## Which inputs and reports?

Use the same [World fork 204](RAY_TRANSPORT.md), v5 Level 202 job
`20261216-v5-r13952-02`, shot 0. U is 1600534729 and T is 1600534550.
The receipt pins the manifest, extract and homes. Use the [same
intermediate detector](VISIT_STRINGS.md). After missing $j=0,\ldots,7$
whole lists, U lets its first visit pass and reads local visits 2–8
on one specimen. Keep each hit and miss in order. Recording an answer
projects onto that whole occupancy sector and changes later probabilities.

Use independent preparations with one fixed distribution per bank.
In the first test mix the [five programmes](JOINT_RAY.md) arbitrarily.
The second allows all distributions on the six polar commands
$(+X,-X,+Y,-Y,+Z,-Z)$ crossed with the six delivered letters, including
correlated choices. Neither promises arbitrary coherent combinations of
commands. Simulate eight banks per test, including vertices and interior
mixtures. Keep U blind to their weights, start labels and T counts.

## Uniform guarantee

For each possible offset stack the string laws for the allowed inputs
as rows of $D_j$. For each pair $i<j$ choose a score $w$ on strings in
$[0,1]$ to maximize $\min D_iw-\max D_jw$. Use the midpoint as cut.
The [integer check](test_short_clock.py) recomputes every probability
using the nine neutral exchanges per list and verifies the following
**one-sided** margins from the cut after rounding scores and cuts to
millionths. Convexity extends each bound to every permitted mixture.
No optimality of the numerical solver is needed.

| Launch menu | Shortest identifying prefix | Seven-bit margin lower bound | Releases per bank |
|---|---:|---:|---:|
| Five programmes | 3 | .01875 | 32,768 |
| 36 command pairs | 5 | .00450 | 524,288 |

Retain an offset only if its side wins all seven comparisons involving
it. Abstain if none survives. With margin $d$ and $N$
independent strings, the probability of losing any specified comparison
involving the correct start is at most $\exp(-2Nd^2)<\exp(-21)$.

**Why the shorter prefixes fail.** Compare offsets zero and one. With
two answers in the five-programme case or four in the broader case,
the test gives positive rational coefficients annihilating the stacked
rows of $D_0$ and $-D_1$ restricted to those prefixes. Both sides
have equal total weight by normalization. They therefore give identical
string laws yet T's second-visit probabilities differ by over .045
and .120 respectively. Adding one answer strictly separates all 28
pairs in each model. These minima concern exact distributions of
prefixes starting at local visit two, with unseen launch weights.
The sample budgets above use all seven answers.

## A separate T test

On independent copies without U measurements, reserve T visits 2 and
$j+9$ counted from release. For each candidate $j$ and target choose
a separate score $v$ of small range $R$ such that $D_jv$ reproduces
the target probabilities on all inputs. The certificate bounds the
rounding bias by $10^{-6}$. Compare with $N$ fresh T outcomes per
target using allowance
$$
10^{-6}+\sqrt{21(R^2+1)/(2N)} .
$$
Hoeffding applies to complete U strings and independent T answers.
The true offset and its scores are fixed before sampling. Cover its
seven comparisons and both two-sided T errors, then union over the
16 banks. Failure, including abstention, is at most
$16(7+4)e^{-21}<10^{-6}$. No independence between scores is needed.

All 16 starts were recovered. All 32 held discrepancies were below
.015. The visit-two allowances were below .074 and .116, respectively,
and the later allowances below .026 and .033. The first two inputs in
each test give disjoint visit-two predictions at this resolution.
The smaller $1/128$ correlation step of the balanced preparations
is unresolved by these bounds. The counts are simulated follow-ups.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -Werror -m "$p.short_clock"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_short_clock"
~~~
