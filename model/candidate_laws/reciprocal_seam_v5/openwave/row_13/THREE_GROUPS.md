# Which groups must return on the released ten?

**OW-13 · 2a.** After any delay the holders have a positive chance
to find **three disjoint groups of three**, each with two positives
and one weak charge. They also have a positive chance to find a pair
of ranks separated by at least two intervening seats. Both bounds
hold for **every** input on the specified release. Even a preparation
intended to fly apart must occasionally look grouped.

[Integer proof](three_groups.py) · [Coefficients](three_groups.json) ·
[Checks](test_three_groups.py) · [Independent review](GROUP_REVIEW.md) ·
[Direct comparisons and colour control](TRIPLE_CHECK.md)

## Ask once per copy

**2b · Registration.** Use the [ten homes](../baryons/GUIDE.md) matched
by seven receivers in the holographic reconstruction of Level 202,
`20261216-v5-r13952-02`, shot zero. The coefficient file identifies
the homes and the SHA-256 of the campaign manifest. The openings are
archived. These are prepared [outward releases](OUTWARD.md) with
two singles of each letter, blank exterior, coherent cumulative
electric readings, faces and shortcut held. Keep **all nine**
neighbour exchanges including 8. The comparison uses seat order.
Several seats coincide in an opening projection.

At the next A appointment after any delay, count A (6,2), B (7,1,5),
C (4,8,0), D (3) by left seat, including waits on the holders'
continuing local records. Pick sweep $j=0,\ldots,192$ with probability
proportional to $(4/5)^{|j-96|}$. Pick one of its four appointments
uniformly. Just before that appointment take a single terminal
report on a fresh copy. Keep misses. No intermediate marks or outside
clock enter. The same ten charge answers suffice for all four tests.

Sort the six positive seats $x_1<\cdots<x_6$. Pair ranks 12, 34 and
56. These ranks describe **this report**. They carry no permanent
identity. Each weak answer is neutral or −3 in thirds.

| Question on the selected report | Guaranteed probability above |
|---|---:|
| Can three disjoint consecutive triples each contain two positives and one weak? | .00000017 |
| Does each pair have at most one intervening seat, with some pair touching? | .0059 |
| Does some pair have at least two intervening seats? | .0016 |
| Are there three consecutive positive seats anywhere? | .035 |

For the first test the spare weak seat can be 0, 3, 6 or 9. Count
each success once. The second and third events are incompatible.
Neither occurs for gaps $(2,2,2)$. The bounds concern separate
frequencies under one stop distribution. Resolving the weakest floor
against zero would require absolute errors below .000000085 per arm.
The [direct calculations](TRIPLE_CHECK.md) compare particular launches
at different stopping schedules.

## Why even coherent preparations obey the bounds

**1 → 2a · Local inequality.** At each appointment split the 210
possible positive layouts into blocks. Keep fixed the idle bits and
the number of positives on each active link. The turn preserves
the total probability $m$ of each block. At a link with one positive
pick either orientation before and independently either one after.
Write $a,b$ for their probabilities within that block, counting all
attempts. Then

$$7a+7b\ge 2m.$$

Indeed, the other disjoint turns preserve this marginal. With all
other letters specified, the [two-order gate](RANK_MEETING.md) has
hop and stay probabilities at least $24/49$. For the hop use
$g=\pi/4$, $r^2=g^2+(\Delta/216)^2$, $|\Delta|\le36$ and
$g^2(\sin r/r)^2\ge g^2(1-r^2/6)^2>24/49$. It is at most
$\sin^2(g)=1/2$ by decreasing sinc. The two rank-one projectors
in the incoming basis have overlap in magnitude at most $5/7$.
Their sum has least eigenvalue at least $2/7$. Sum over orthogonal
letter blocks. Entanglement and a reference system are allowed.
The two rates use separate copies, so this proof assigns no joint
trajectory to the contacts.

## A finite sum with both ends included

For the five cuts of one sweep write $p_t$ for the distribution
over the 210 answers. On the first four cuts take the event indicator
and on the last take zero. Multiply by $10^{12}$. Add the deposited
nonnegative multiples of $2m-7a-7b$ and signed multiples of each block
balance. This can only lower the score. The [checker](three_groups.py)
builds 1,272 inequalities and 433 balances in order. Call the five
resulting integer vectors $r_0,\ldots,r_4$.

Each end distribution is exactly the next start. In units of the
current sweep weight, the previous sweep therefore contributes either
$4r_4/5$ or $5r_4/4$ there. A lower bound for the sum of four cuts is

$$
 B=\min_{x,\,u\in\{4/5,5/4\}}(r_0(x)+u r_4(x))
    +\sum_{i=1}^3\min_x r_i(x).
$$

Use the first ratio also on the very first sweep. Subtract the
extra term there and include the last unpaired end. With
$e=(4/5)^{96}$, $Z=1+8(1-e)$, the finite bound is

$$
 \frac{B-e((4/5)\max r_4-\min r_4)/Z}{4\cdot10^{12}} .
$$

This calculation uses integer and rational arithmetic. A numerical
search found the weights. Neither optimality nor periodicity of the
answers is a premise. Parking every exchange on positives at 0–5
gives zero for the first question and violates a local inequality.
A stochastic exchange with the same hop probabilities also obeys
the inequalities. This explains why the [colour comparison](TRIPLE_CHECK.md#a-separate-fifth-question-with-a-movable-spare)
adds information. Binding requires a physical separation test and
identification of the carriers.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_13
.venv/bin/python -B -m "$p.three_groups"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_three_groups" "$p.test_triple_check"
~~~
