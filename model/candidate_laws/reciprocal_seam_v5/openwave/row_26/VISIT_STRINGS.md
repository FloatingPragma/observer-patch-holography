# What can U recover by asking seven times in a row?

**2a · A repeated measurement.** U keeps one seven-bit string on
each release. The distribution of these strings distinguishes all
joint launches on the ten-dimensional delivery support when the start
is known. For the actual mixtures U also recovers a hidden start and
predicts two readings at T. Each specimen supplies **one string**.
The inversion uses many independent specimens.

**2b · Clock comparison.** U counts CU encounters following UT.
T counts TH following UT. The calibration matches their appointments
and keeps the number of missed appointments constant across a bank.
It recovers an integer offset relative to this preparation. It supplies
no proper duration, bearing or geometric response.

[Calculation](visit_strings.py) · [Counts](visit_strings.json) ·
[Exact checks](test_visit_strings.py) · [Separate terminal questions](ONE_HOME.md)

## Protocol and disturbance

Use the [registered ten homes and prepared release](RAY_TRANSPORT.md)
on v5 World fork 204, Level 202 job `20261216-v5-r13952-02`, shot 0.
U is 1600534729 and T is 1600534550. The receipt pins the manifest
and extract. The records below are simulated follow-ups. They use the
[free tree release](../../SPEC.md#release-and-detection) and a supplied
sharp, repeatable occupancy detector at U. It retains just the bit,
preserving coherence within each answer. No feedback, retry after
launch or read of any other site enters U's record.

After missing $j$ complete lists U leaves local visit one unmarked,
then reads visits 2–8 on the same copy. Keep all misses. The final
two layers of each list miss U and T, so either question commutes
with finishing that list. For example, in all three [balanced
preparations](JOINT_RAY.md), with $j=0$ U sees a hit at visit two
with probability $13/64$. Reading U at visit one and ignoring the result
changes this to $81/512$. Thus the separate terminal protocols cannot
simply reuse a single copy.

## Exact identifiability

Let $W$ be the four-layer release list, $J$ the delivery embedding
and $P_1,P_0$ U's occupied and empty projections. For a string $s$ use
$$
K_s=P_{s_k}W\cdots P_{s_1}W W^{j+1}J,\qquad F_s=K_s^*K_s .
$$
Let $D_j$ stack the real Hermitian coordinates of these effects.
They sum to the trace comparison in the input frame.
The tests propagate the two integer components of each amplitude,
omitting the common electric phase and powers of two. Full rank modulo
1009 proves the corresponding real lower bound.

| Input class | U visits | Rank |
|---|---|---:|
| Five delivery modes times H,Y, each known $j=0,\ldots,7$ | 2–8 | 100 |
| Any delivery on eight sites times H,Y, $j=0$ | 2–10 | 256 |

These lengths are minimal for arbitrary mixtures on the respective
support, one prescribed binary occupancy protocol and no extra memory
coupled to the release. Six bits give at most 64 effects. For the
broader support even eight bits fail. After a first hit only nine
positions remain for the other neutral. All hit descendants together
span at most $9^2$ effects, and a first miss has at most 128 leaves.
The total is at most $209<256$. A missing direction has zero trace
and produces two indistinguishable small perturbations of the uniform
mixture. This argument does not require that all such mixtures are
available in the five tested preparations.

Allow all ten-dimensional inputs and unknown $j=0,\ldots,7$.
For eight bits (visits 2–9) each juxtaposition $[D_i,D_j]$, $i<j$,
has rank 200 except at adjacent offsets, where it has rank 199.
The [exact one-list ambiguity](test_one_home.py) survives any common
subsequent monitoring. Its two projectors span the one relation, so
they are the only normalized confusion at those adjacent offsets.

## Seven bits suffice for the prepared clock test

The six delivered letters split into three independent odd modes and
two even modes under simultaneous interchange of DB, AC, XZ and UT.
[The five mixtures](JOINT_RAY.md) have no coherence between the two
blocks, even when correlated with H,Y. This leaves $6^2+4^2=52$
parameters. Every pair of seven-bit tables restricted to these blocks
has exact combined rank **104**. For each pair a linear score of the
histogram therefore has mean $+1$ at the first offset and $-1$ at
the second, independent of the unknown launch probabilities.

Draw $N=2^{36}$ complete strings per bank as grouped multinomial
counts, oldest bit first, hit = 1. Test all eight offsets in shuffled
order. Retain a candidate unless a score excludes it. If one remains,
predict T occupancy on **fresh, unmonitored** copies at TH visit two
from release and at visit $j+9$, one beyond the tape. T's earlier
reading is sensitive to the hidden correlation even though both
marginals agree. Its probabilities for aligned, independent and
reversed launches are $52/128,51/128,50/128$.

For a score with string weights of range $R$, the simultaneous
allowance is
$$
10^{-9}+\sqrt{(R^2+h)\log(704\cdot10^6)/(2N)} .
$$
Use $h=1$ for comparison with an independent bank of $N$ T answers,
zero for offset scores. Hoeffding applies to complete strings.
Union over $8(28+2\cdot8)$ scores covers selection at failure
probability at most $10^{-6}$. The extra term covers the checked
numerical operator residual. The largest offset allowance is below
.214. All eight origins were recovered, and all 16 held discrepancies
were below .000091 with individual allowances below .00170. These
bounds assume the stated calibration, sharp instrument and stable
preparation. Short tapes can still require many repetitions.

From the repository root

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -Werror -m "$p.visit_strings"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_visit_strings" "$p.test_one_home"
~~~
