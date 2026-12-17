# Four terminal measurements predict what H and Y will record

**2a · A held comparison with interference.** With both source programs
hidden, four choices at the receiver predict all 23 waiting probabilities
at H and at Y. The largest difference in 276 comparisons is below .0000282.
Both receivers confirm a sign reversal that the earlier sharp pair totals
cannot see. The prediction applies to any preparation on the measured
five-dimensional span, including coherent alternatives.

**2b · What this tests.** H and Y count repeated local appointments at
[one interacting station](../row_27/probe_geometry.md). They distinguish a change in the delivered
field that looks like a timing effect. The comparison still needs a
physical ruler and independent proper clocks to test gravitational
bending or time dilation. A [clock built from spatial signs](RECORD_CLOCK.md)
would repeat the ruler.

[Plan](HELD_PHASE_PLAN.md) · [Four settings](held_phase.py) ·
[Receiver counts](held_phase.json) · [Rank and tests](test_held_phase.py) ·
[The second instrument](../row_27/wait_operator.md)

## What a receiver can decide before the probe arrives

Use the [same eight homes](UNTAGGED.md) on v5 Level 202 World fork 204,
job `20261216-v5-r13952-02`, shot 0. The manifest and extract digests are
in the counts. The starts, isolation, settings and repeated trials are
supplied. The archived opening identifies the homes. The subsequent
comparisons are simulated follow-ups. On any fresh copy the receiver
chooses either a terminal comparison or the material experiment.
Doing both on a single copy would change the second reading.

* **Terminal comparison.** After the 54 visits and the two exposures,
  take 32 additional turns as specified by one row below, in order.
  Only then ask the eight homes where the neutral arrived. Record
  exactly one of the eight answers per launch. Digits 0 through 6
  mean DB, BA, AC, CX, XZ, CU and UT respectively.
* **Material comparison.** On other copies from the same distribution,
  use the [independent neutral and TH connection](../row_27/material_rate.md).
  At each HY appointment ask H alone, or Y alone on a separate bank.
  Record a first hit, or no hit through appointment 23. These counts
  use the local questions on HY. The 32 terminal turns supply no
  elapsed time for H or Y.

~~~text
35014106450324141261122562241106
61266534306043363302454411465610
46566020660166455424466421302115
25253515506505551050156160633434
~~~

The four words were chosen by numerical conditioning on the delivered
span. The search sampled 6,000 sets at each of lengths 10, 16, 22, 32
and 46, using seed 204. Trial replacements of individual words improved
the smallest singular value. No H or Y survival rate enters that
selection. The frozen words suffice to rerun every prediction.

## Four settings are necessary in this measurement class

The six columns after delivery have one linear relation. The sum
of the two active columns is the same on the two programs. Keep the
first three and the plus program's first and last. Let $B$ be an
orthonormal frame on that span. If $U_i$ is a terminal word and $e_j$
a sharp seat, write
$$
 Q_{ij}=B^* U_i^* e_j e_j^* U_i B.
$$
Use the real coordinates of a Hermitian matrix given by its diagonal
and $\sqrt2$ times the real and imaginary parts above the diagonal.
Stack the 32 rows of coordinates to form $Q$. Its rank is **25**.
The numerical smallest singular value is .17135. The independent
integer check uses the original five columns in place of $B$, clears
powers of two and obtains rank 25 modulo 1009. Thus it has full rank
over the reals. The exact column relation and this rank also certify
dimension five.

The [material effects](../row_27/wait_operator.md) through appointment
13 together with the unit span the same 25 real directions. Every
eight-answer measurement supplies at most seven new directions beyond
the unit. Three such settings give at most 22. A missing direction
is a traceless difference of two positive preparations after scaling
about the uniform reference on this span. Some material question would
distinguish them. The lower bound assumes arbitrary preparations on
that full span and one eight-outcome read per fixed setting. A smaller
source family or additional recorded outcomes can reduce the need.

For each survival effect $E$ on the original eight seats, solve
$$
 B^* E B=\sum_{ij} w_{ij} Q_{ij}.
$$
The pseudoinverse gives a fixed score for each terminal answer.
Sum the four empirical mean scores to forecast one probability.
The maximum numerical effect residual in Frobenius norm is below
$10^{-12}$. The forecast receives neither input labels nor weights.
The operator identity fixes all the probabilities on the stated span,
even when two source histories cannot be distinguished. No choice of
a hidden route is needed.

## A prediction the earlier instrument missed

Use both signs of load and transfer from the
[classical comparison](../row_27/blind_wait.md). Add the two coherent
loading arms from its control. Their hidden phase preserves the three
earlier inverse pair distributions and the mean delivery cost.
[Two early checks](../row_27/early_alias.md) can also mistake this
effect for a different classical preparation.

Write $S_\pm(n)$ for the share still waiting after $n$ questions.
For the contrast $S_+(19)-S_-(20)$ the four terminal banks predict
the following values. All entries are **in millionths** rounded
to the nearest unit.

| Source | H predicted | H held | Y predicted | Y held |
|---|---:|---:|---:|---:|
| Load | −1179 | −1180 | −344 | −353 |
| Transfer | 2862 | 2859 | 4289 | 4285 |
| Coherent load | 161 | 161 | 49 | 46 |

The four terminal settings each have $2^{32}$ simulated trials per arm,
drawn in groups from the exact-law outcome probabilities evaluated
numerically. The earlier material banks have $2^{30}$ attempts per
arm. The new coherent material counts use $2^{32}$ attempts per arm.
The comparison with the earlier banks is retrospective. The additional
coherent counts are independent samples of the same specified dynamics.
Repeated measurement costs include a fresh delivery on each copy.
No claim is made for an uncontrolled release from the slice.

**Uncertainty.** Let $V=\sum_i(\max_j w_{ij}-\min_j w_{ij})^2/2^{32}$
and $L=\log(4096/10^{-6})$. For a forecast use Hoeffding radius
$\sqrt{VL/2}$. To compare with a held frequency from $n$ launches add
$1/n$ to $V$ before taking the root. For a difference add the two
independent contributions. All 276 individual comparisons are within
their bands, each below .000104. Both forecast contrast radii at 19
are below .000010.

For the held contrast itself the individual Hoeffding bands place
both true survival probabilities below .05. For two independent
samples of size $n$ this gives total variance below $.1/n$.
Bernstein's inequality gives the difference radius
$\sqrt{.2 L/n}+2L/(3n)$. In particular the coherent Y result is
positive even with the radius .000033. Apply the latter bound when
the true probabilities are below .05. Otherwise passing the first
check is already a Hoeffding failure. A union bound over fewer than
2,048 statements covers the selection and all these comparisons at
failure probability at most $10^{-6}$. Stops within one bank can
be dependent. Probabilities in the receipt are rounded to $10^{-10}$.
These are sampling errors. Calibration drift, unsupported preparations
and measurement errors beyond the stated simulations are separate.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -Werror -m "$p.held_phase"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_held_phase"
~~~
