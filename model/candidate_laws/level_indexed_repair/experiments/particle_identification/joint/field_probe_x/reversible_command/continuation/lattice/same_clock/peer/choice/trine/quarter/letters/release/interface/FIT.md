# What a common quantum calibration would have to predict

**2a · Exact worst errors for the [fixed registration](README.md).** A calibration gives one positive trace-one matrix per preparation and a quantum measurement per allowed experiment. It mixes preparations affinely and assigns identical matrices whenever every permitted comparison agrees. We allow any finite dimension, arbitrary effects and any change of basis. Error is the largest total variation distance between predicted and observed answer distributions, over the stated preparations and allowed experiments. This measures a discrepancy between probability tables. It is independent of sampling noise or the rate of a clock.

| Admitted preparations and their mixtures | Least worst error of a positive matrix model |
|---|---:|
| Z±, M± and N±, with the original enrollment weights | $(7-2\sqrt{11})/20$, about 1.83% |
| All 64 individual straight instructions | $(5-2\sqrt2)/8$, about 27.14% |

The second test adds control of the source. Each individual instruction has a finite script, and the operator tells the detector nothing about which was used. Both bounds use the same four exterior questions. Both optimal fits also cover randomized questions and feedback. The [check](fit.py) verifies the constructions against the decoded answers. The proofs follow.

## Six preparations

Write $\Omega_A=(\rho_{A+}+\rho_{A-})/2$ and $\Delta_A=(\rho_{A+}-\rho_{A-})/2$. The measured marginals give

$$
\Omega_Z=\Omega_M,\qquad \Delta_Z+\Delta_M+\Delta_N=0.
$$

The latter compares equal mixtures of the three positive and of the three negative poles. The four joint laws agree in each identity, hence by the [first-payment argument](README.md#why-four-questions-suffice) so does every exterior comparison. The six probability vectors have rank four. These are their only independent linear relations.

Apply the [two-question bound](../../../../../../../../../../../../../../../openRSI/measurement/clock/REFIT.md#a-bound-allowing-arbitrary-effects) on Z± and M±. The setting 0 product pair is $(z,m)$. Setting 3 gives $n$ as its second product. If the worst error is $d$, the frequency $b$ of correct opposite-sign answers is at least $3/4-d$ and the frequency $e$ of incorrect opposite-sign answers is at most $d$. Let $H$ denote the signed N detector. The second identity gives a stronger lower limit than the four-pole test, since N± themselves answer their sign with certainty.

$$
1/2-d\le \operatorname{tr}(H\Delta_N)/2
=-\operatorname{tr}(H(\Delta_Z+\Delta_M))/2
\le 1-(\sqrt b-\sqrt e)^2
\le 1/4+2\sqrt{d(3/4-d)}
$$

for $d$ below the claimed bound. The first crossing solves $80d^2-56d+1=0$.

### Attaining the bound

Take the smaller root, $a=1/4-d$ and $b'=3/4-2d$. Use two mutually orthogonal qubit sectors labelled by the product $c$ of the C signs. On each sector write the matrix for sign $s$ as $(wI+sD)/2$. Use anticommuting Pauli matrices $X,Z'$.

| Preparation | $c=+1$ sector $(w,D)$ | $c=-1$ sector $(w,D)$ |
|---|---|---|
| Z | $(1/4,X/4)$ | $(3/4,aX+b'Z')$ |
| M | $(1/4,X/4)$ | $(3/4,aX-b'Z')$ |
| N | $(1/2,-X/2)$ | $(1/2,-2aX)$ |

These obey both identities. Positivity follows from $a^2+(b')^2=9/16$. The signed detectors for the first product are

| Setting | $c=+1$ | $c=-1$ |
|---|---|---|
| 0 | $X$ | $Z'$ |
| 1 and 2 | $0$ | $-X/(8a)-3Z'/(8b')$ |
| 3 | $-X$ | $X$ |

Report the second product as $c$ times the first. The positive sector is exact. On the negative sector the largest unconditional error is $d$ for every pole, with zero error at settings 1 and 2.

To see why this covers feedback, reveal the C pair first, allowing even more control than the experiment. For each $c$ the U sign of C is fair. The first A or B sign requested is also fair independently of it and of the product. Use independent coins for these signs. Once the last side is selected, measure the first product and infer the missing sign. This is a quantum measurement with classical processing. The identical sampling rule with the true product law recovers the measured marginals because all four orientations are uniform conditional on the product and $c$. Only the negative sector can incur error, bounded by $d$ after weighting. Every permitted decision tree therefore has error at most $d$.

## The 64 instructions

Fix both C signs. Write $x=(x_0,x_1)$ for the two A signs and $y=(y_0,y_1)$ for the B signs. The 16 inputs give all possibilities. No detector sees both $x$ signs or both $y$ signs. Thus for each product of signs involving either forbidden pair, the mixtures over its positive and negative halves give identical records. Their matrix difference vanishes. Expanding in products of signs, the only possible normalized states on the support of their uniform mean $\Omega$ have the form

$$
\Omega^{-1/2}\rho_{xy}\Omega^{-1/2}
= I+\sum_i x_i A_i+\sum_j y_j B_j+\sum_{ij} x_i y_j D_{ij}.
$$

Each of the three sums separately lies between $-I$ and $I$. For the first, average over $y$ and compare $x$ with $-x$. For the last average $(x,y)$ with $(-x,-y)$ and repeat after reversing $x$. Squaring and averaging gives $\sum_i A_i^2\le I$, $\sum_j B_j^2\le I$ and $\sum_{ij}D_{ij}^2\le I$. No commutation assumption enters.

Request $x_i,y_j$ and score both right. For any four-outcome measurement, its signed first, second and product marginals are contractions. Expanding the success indicator $(1+x_i\hat x)(1+y_j\hat y)/4$, each correlation averaged over the 16 inputs is bounded by

$$
\operatorname{tr}\Omega |H|\le\sqrt{\operatorname{tr}\Omega H^2}
$$

for $H=A_i,B_j,D_{ij}$ respectively. Indeed the corresponding signed effect, weighted on both sides by $\sqrt\Omega$, lies between $-\Omega$ and $\Omega$. Average also over the four requests. The three sums of squares then give

$$
P(\text{both right})\le(1+1/\sqrt2+1/\sqrt2+1/2)/4.
$$

The actual readings always give both signs. Some input and request must therefore have at least the stated error.

### An optimal fit

Keep the C signs exactly in four orthogonal sectors. Within each, take a product of two qubit states, one for each of $x,y$. Use $(I+(x_0X+x_1Z')/\sqrt2)/2$ for the first and the same formula with $y$ for the second. Its expansion contains only observable products, so all equivalent mixtures agree. Reading $X$ or $Z'$ succeeds with probability $(1+1/\sqrt2)/2$ in each arm. Even if the next choice depends on a previous reading, the other arm has the same success guarantee. Coupling to an exact transcript, the two transcripts agree at least whenever both signs are right. This attains the bound for the full allowed class.

## What would remove the discrepancy?

On the full instruction set every two distinct inputs can be told apart with certainty by **some** allowed setting. An exact positive fit would therefore put them on mutually orthogonal supports. It would distinguish even the two equal mixtures of inputs with opposite A parity. The exterior observers score only one half on this comparison. Replacing their detector by one that retains all private writing instructions would permit an exact diagonal fit. It would change the observations available in the experiment. A common time conversion alone changes no answer here.

An effective theory may restrict preparation or distinguish more histories than this observer group does. The measured disagreement concerns a representation that identifies **all** mixtures indistinguishable for this group. The experiment does not establish a failure of quantum physics for other observers or preparations.
