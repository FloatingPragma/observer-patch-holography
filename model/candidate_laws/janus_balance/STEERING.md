# Can an axial comparison fix a different joint reading?

**The observed comparisons leave a gap.** A common local table would put the chance of two negative answers on the remaining question below .09621. Keeping the single-home response bound after conditioning on the partner's answer would require a probability above .11912. Both conclusions assume that the different directed settings can be compared as specified below. Neither is a measurement of the missing event.

[Plan](STEERING_PLAN.md) · [Service](steering.py) · [Readers and audit](steering_trial.py) · [Counts](steering.json) · [Reconstruction](steering_prediction.py) · [Checks](test_steering.py)

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This tests an identification behind OPH-04 and OPH-05. The earlier [joint step test](JOINT_STEP.md) assumed a coherent change of two questions. Here the exact reconstruction starts with directed comparisons and an assumption about what a single detector can report. No pair operator enters the reconstruction.

## 1 · What is actually asked

Take a matched pair on the [single opening](CONTACT.md). Use its public parity $s$ and align the ring sense accordingly. Denote by $D$ the neighbour of 1 in the sense $-s$ about 0. For positive parity this is 5, for negative it is 7. Both use fresh inputs at port 1.

Ask both on 0. In a separate comparison the left home first answers on 0. On direct receipt of this sign the right home turns its question from $D$ by one step, in direction $s$ times the sign, before answering. Repeat with the roles reversed. In control the second home gets the same kind of message but leaves the question at $D$. The settings, resets, matching and schedule of questions are supplied. These are directed measurements at different positions in a local book. No global time or propagation speed is used.

A positive axial reply puts the second question on port 1. Its reply is then certainly positive. A negative axial reply puts the second question two places away from 1. Its mean is $-g$ with $g=1/\sqrt5$. These predictions use just the native sharp signs.

## 2a · A test on delivered reports

Use $c$ for the probability of two negatives on 00. In each directed setting let $r$ be the chance of a negative second answer and $l$ the chance that this occurs together with a positive axial answer. Let $p$ stand for the probability of both negatives on $DD$ in a proposed joint interpretation. For the comparison we require the same marginals whenever a nominal setting is repeated.

**Common local replies.** If the settings merely reveal two local answers per home, two negatives on $D$ require both negatives on 0 or at least one of the two leakage events counted by $l$. Thus $p\le c+l_1+l_2$. This includes arbitrary shared randomness and local response functions as in the [local content test](JOINT_STEP.md).

**Conditional single-home rule.** Instead require that conditioning on a remote outcome still leaves a [response vector of length at most one](DERIVATION.md#2a--six-comparisons-determine-the-full-bound) for a home over all its possible questions. This is a new premise on comparisons between homes. It would follow for actual local preparations from the same sharp representation, or from the response bound on the conditional tables themselves. Closure for an isolated detector does not establish it for a remote selection.

Conditional on a negative second answer the first home's axial mean is $2l/r-1$ for $r>0$. The transverse part of its vector has length at most $2\sqrt{l(r-l)}/r$. The component of $D$ along 0 is $g$ and its transverse length is $2g$. Projection therefore gives, in each direction,

$$
p\ge (1+g)r/2-g l-2g\sqrt{l(r-l)} .
$$

At $r=0$ the lower bound is zero. At $l=0$ the axial reply under selection is certain and the first home's whole conditional response is fixed. Then $p=(1+g)r/2$.

### What the books say

The [receipt](steering.json) covers 128 complete 80-home releases in each arm. Its pair counts are ordered $--,-+,+-,++$, axial answer first for the directed rows. The pair partners recover identical counts from their separate books. The audit reconstructs the native signs, requests, first reports, later copies and terminal deliveries, with all three orders checked on the first booking of each arm.

| Reading | Directed | Control |
| --- | ---: | ---: |
| Signed reference product, 5,120 pairs | .44805 | .43633 |
| Two negatives on 00 | 795 | 825 |
| Left first, second negative | 2,011 | 2,844 |
| Left first, leakage | 0 | 2,057 |
| Right first, second negative | 2,018 | 2,839 |
| Right first, leakage | 0 | 2,100 |

All event counts have denominator 10,240. The [planned intervals](STEERING_PLAN.md) use the ordinary ideal ticket assumptions across disjoint pairs, releases and fresh uses of the same pair. The two uses have the same probabilities for either opening parity. No independence across different means is needed. The simultaneous coverage is at least 95 percent. For the zero counts the one-sided upper limit is .000603 rounded up. Both controls and both ordinary directions contain their planned predictions.

In the directed arm the local upper bound is .09621 rounded up. The conditional lower bounds are .11912 and .11959 rounded down. The control leaves overlap. The result rejects the conjunction of the two interpretations on the specified comparisons. The two actual protocols use messages and the premises could fail at the identification of their settings. This is not a Bell experiment.

## 2b · From exact directed predictions to all sharp questions

Here use the exact sign probabilities under the stated draws. The measured intervals above do not establish exact zeros. For positive parity write $d(a,b)$ for the native sharp mean between ports $a,b$. The directed instrument can be asked at any port $a$. Turning the question by a positive or negative step is equivalent to leaving it alone and changing the input to 5 or 7 respectively. Hence the mean $M(a)$ and the product with the axial answer $C(a,0)$ satisfy

$$
M(a)\pm C(a,0)=(1\pm g)d(a,u_\pm),\qquad u_+=5,\quad u_-=7 .
$$

At 5 a negative second answer forces the first input response to be exactly opposite 0 under the conditional bound. At 7 it forces 0, since the negative axial reply would turn 7 to 1. Consequently

$$
C(a,5)=M(a)+(1-M(5))d(a,0),\qquad
C(a,7)=M(a)-(1-M(7))d(a,0).
$$

For every fixed first outcome the second response must also be a vector. Its unnormalized mean is linear in the second direction. Thus the three independent columns on 0, 5 and 7 determine the rest by the native Gram table. The construction uses only this linear reconstruction, the two extreme conditional replies and the axial probabilities. Negative parity exchanges the two senses. In particular $C(5,5)=(3+2g)/5$ for positive parity. The [independent calculation](joint_step.py) by coherent conjugation agrees on all 36 axis pairs.

### What each home would need to retain

Given remote sign $j$ on $b$ the local table is
$V_{bj}(a)=(M(a)+j C(a,b))/(1+jM(b))$.
The [exact checks](test_steering.py) verify positivity and the unit response norm for all twelve conditional vectors. They are all different. Only four coincide with a signed native port. A nontrivial mixture of different unit vectors has length strictly below one, so randomizing the twelve old resets cannot produce the remaining eight. A reader able to condition on the remote report needs a different local response rule for them.

There is an exact additional consistency test. Use the inner product of six contrasts divided by two, denoted by a dot below. Put $w_{bj}=1+jM(b)$. Direct substitution on all 144 alternatives gives

$$
w_{ai} w_{bj}(1-V_{ai}\cdot V_{bj})=(1-M\cdot M)(1-ij\,d(a,b)).
$$

In homogeneous coordinates $(1,v)$ this is preservation of the Lorentz form up to one scale by the linear map sending $(1,j u_b)$ to $w_{bj}(1,V_{bj})$, where $u_b$ is the unit vector at port $b$. The images are linear by the preceding formula and the input rays span four dimensions. The scale is positive. These are **response coordinates**. The identity gives no physical metric, elapsed time or gravity.

The [private comparison count](SIGN_CHANNEL.md) shows how the same twelve labels can supply every sharp reply after a remote report. No native protocol for producing all these conditional alternatives at causally separate decisions follows from the identity. The next comparison must specify how the remote conditioning is implemented and which messages are visible. A model that supplies only the ordinary local resets, or that learns the remote setting before answering, cannot claim that result.

~~~sh
python -B -m model.candidate_laws.janus_balance.steering_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_steering.py
~~~
