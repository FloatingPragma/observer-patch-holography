# What one open group can reveal

**2a · Finite implication on the [four-group apparatus](README.md).** A single trial uses one fresh instruction, chosen independently of the later question. Permit all exterior records and the entire history of any one source group. Its choice can be made in advance or from exterior information, once per trial. A registered private writer counts as that group. No additional registration in a second group, rehearsal of the same hidden draw, private feedback from other groups, reset or change of the cyclic doors. The laboratory can choose payments, holds and funding adaptively using what it has learned. Keep the recorded preparation fixed through the writing phase. Each gate can independently use either relay order.

## Bound what reaches the exterior

Use bits with 1 meaning minus. There are three writer orders per group, for U and the two alternatives V and V′. Each order is readable from its writer's first two entries. The [replay](read.py) verifies the two possible orders for each writer and the answers from both first doors. A freely disclosed group can supply at most its three binary instructions in addition to known choices and subsequent messages. For a hidden group, apply the [first-payment argument](../../../../../../../../../../../../../openRSI/measurement/clock/mark/ACCESS.md#why-only-the-first-payer-matters) as follows.

* After loading, the other private registers have mask 7. Their hands, stocks and counts are independent of writer order. No pair page has been made, and no private clock in this hidden group is registered. The two surviving masks at U and V contain 3 and 5 respectively. Before either issues, incoming payments can only enlarge these masks. Enlarging a mask that already contains two labels cannot create a new two-label page.
* Whichever issues first must first pay the other. The two occupy opposite lanes, and a mounted payment delivers immediately. The recipient's mask becomes 7. The first payer can expose its own sign. The other sign now survives only in private records that do not steer later actions. Copying pages, propagating dates and issuing to subsequent doors cannot retrieve it.
* The laboratory learns at most one of U, V, V′ at each still hidden group. This remains true if it interrupts the later service or combines the signals. A hidden group cannot itself volunteer its retained history under these conditions. An earlier [paid disclosure](../letters/README.md) illustrates why this condition matters.

We can therefore give a hypothetical reader **all three** instructions at one position and **one** at each other position. These six bits include every possible dependence of the permitted transcript on the preparation. When choices depend on earlier readings, refine each completed branch separately. If a bit was never needed, sum over it. Independent laboratory randomness can be conditioned on first.

## Why just one product remains

All additions in this paragraph are modulo two. Let $v$ be the three old split bits, $f$ the old U bits, $z$ their total parity and $R(v)=(v_0+v_1+v_2,v_2,v_0)$. The [device](device.py) uses three independent fair order bits $r,p,q$, independent of the old ticket. It sets

$$
u=(f_0+r,f_1,f_2,r),\qquad
a=u+(v,0)+p\mathbf1,\qquad b=u+(R(v),0)+q\mathbf1 .
$$

The new U, V and V′ orders are $u,a,b$. For every old $v,z$ in the [enrollment](../device.py), $u$ is uniform over the eight four-bit words with parity $z$. The gates select which V order the pair exposes. Selecting V according to a three-bit mask $s$ and appending its parity as the fourth selection makes the four signs' product equal to $(-1)^{z+s\cdot v}$ or $(-1)^{z+s\cdot R(v)}$ when the gates all turn. Thus the two settings use the same physical readers and exactly recover the [previous table](../README.md).

Open position $i$. On the other three positions let $A,B$ denote the sets choosing V and V′. Complete each set to even size by including $i$ if necessary, obtaining $A',B'$. Take the parity of the other three answers and $u_i$. Add $u_i+a_i$ if A has odd size and $u_i+b_i$ if B has odd size. Even when both are odd this gives one bit

$$
d=z + A'\cdot(v,0) + B'\cdot(R(v),0) = z+s\cdot v
$$

for a known three-bit mask $s$, since R is linear. At fixed $z,v$, each compatible six-bit record has probability $1/32$. Indeed the open differences determine $p,q$ and the four selected bits then determine $u$. There are eight equally weighted $u$ and four equally weighted choices of $p,q$. Consequently

$$
\Pr(\text{record})=\frac{1+(-1)^d m_s}{64},
$$

where $m_s$ is the signed mean of the old logical question. [Enumeration](check.py) checks this formula on all $12\times108\times64$ entries, including the impossible outcomes. All six equal mixtures of opposite poles have $m_s=0$ for every $s$. The equivalence holds even for later feedback. This explains why the entire trial can protect the comparison despite [the earlier clock leak](../letters/release/interface/REGISTRATION.md).

## A positive calibration and its limits

For each enrolled pole the reader calculates $z_*=m_0$, $x_*=(m_1-m_2)/\sqrt3$, $y_*=(m_4-m_7)/\sqrt3$ and checks $z_*^2+x_*^2+y_*^2=1$. For mixtures average these coordinates. The eight means are the dot products with the directions

$$
Z,\quad (-Z+\sqrt3 X)/2,\quad(-Z-\sqrt3 X)/2,\quad 0,\quad
(-Z+\sqrt3 Y)/2,\quad Z/2,\quad Z/2,\quad(-Z-\sqrt3 Y)/2,
$$

in numerical order, where X, Y and Z are orthogonal unit vectors. Thus for Pauli matrices $\sigma$, the density $(I+\mathbf r\cdot\sigma)/2$ with these coordinates and the effect $(I+(-1)^d\mathbf n_s\cdot\sigma)/64$ give the actual six-bit probabilities. Both are positive. Any coarser outcome adds its disjoint effects. Even in an adaptive experiment the sum over terminal outcomes has expectation one on every pole, so it is the identity because the poles span the Hermitian matrices. This proves a representation for the admitted experiments. It supplies no measurement of every positive operator, and no rule for the subsequent state of a measured source.

**A restriction on classical descriptions.** Suppose equivalent balanced preparations had to use the same distribution over classical alternatives and the response depended only on the question and that alternative. The three certain measurements Z,L,R on their own poles would then have to take definite signs on this common distribution. Each pair has expectation of its product $-1/2$, by conditioning the common distribution on the certain sign. Consequently the expected square of the sum of the three signs would be zero. A sum of three signs is always odd. This rules out the stated classical representation. A model keeping the laboratory's distinct instruction lists for the balanced mixtures evades this argument and explains every individual trial.

**What the phase comparison forces.** Within a positive matrix description identifying equivalent preparations, the [two-trine and T proof](../PROOF.md) now applies on the enlarged domain. The T score is 1, above the commuting transverse bound $(\sqrt7+1)/4$. All three directions anticommute on the common support. Changing all gates sends $(z_*,x_*,y_*)$ to $(z_*,-y_*,x_*)$ on the measured directions. This compares controlled settings. Direct knowledge of the gate command is allowed. No claim that the command is unobservable, that a measured ticket can be reused, or that free time evolution performs this turn is needed.

## Why four groups are necessary in this design

This bound uses **only the measured means and equal mixtures**, without a matrix assumption. Keep one binary choice U or V per group with fixed gates, a single use of each group and five distinct direct settings for Z,L,R,M,N. Keep the ability to inspect one entire group. Require the same direct table including T and the same operational equality of opposite mixtures. The reported sign can be any fixed function of the selected signs for that setting.

Suppose two settings $A,B$ differ at just one group. Open that group. The other choices coincide, so the reader can compute both signs on one trial. This is a joint test with the two required marginals. If $c$ is the signed B mean on the positive A pole, then on balanced A the two signs agree with probability $(1+c)/2$. This follows from the certainty of A on its own poles and the opposite B means.

On any balanced C, let $a,b$ be the corresponding means on positive C. Since $|A+B|$ is twice the indicator of agreement, the agreement probability on each C pole is at least $|a+b|/2$. Likewise disagreement has probability at least $|a-b|/2$. Thus either of these gaps, when positive, distinguishes balanced C from balanced A.

* For two members of either triple Z,L,R or Z,M,N take the third as C. Then $c=-1/2$ and $a=b=-1/2$. Agreement separates the pools by at least **1/4**.
* For L,N or R,M take T. Then $c=1/4$ and $|a-b|=9/8$. Disagreement separates the pools by at least **3/16**.

In fact the first bullet alone suffices. If Z has a selected neighbour in the three-bit cube, they are members of one triple. Otherwise all three neighbours of Z are absent. The other four settings occupy its opposite vertex and all three of that vertex’s neighbours. The setting opposite Z is therefore adjacent to the other non-Z member of its own triple. In either case agreement separates some balanced pools by at least **1/4**. The checker also verifies all 6,720 assignments. With fewer than three choices there are too few settings.

Four groups attain the bound. The five displayed settings have even parity and the calculation above covers all the additional observations. The result is a minimum for this binary access scheme, without imposing any form of the hidden enrollment in the lower bound. It does not bound the number of groups for other kinds of detector.
