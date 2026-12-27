# What must a joint answer leave behind?

A [joint answer](JOINT.md) can be produced with three private signs. Two fresh directions can repeat it at most half the time. Here the home retains the relative turn named by the answer. It can repeat the answer with certainty and predict replies in a different frame. A second test uses later sharp questions to distinguish the two memories.

[Plan](RELATION_PLAN.md) · [Local rule](relation.py) · [Independent replay](relation_trial.py) · [Receipts](relation.json) · [Tests](test_relation.py)

This is a local sequential extension of Janus Balance. Janus is the reference candidate and the final law is open.

## 1 · Substrate

The four turns form a subgroup of the sixty native rotations. Partition the rotations into fifteen left cosets, taking the least unused permutation as each representative. Each coset is one question frame. At a home rotate the first input back by the representative and use the original three signs. For frame $F$ the probability of reporting option $T\in F$ on inputs $p,q$ is then $(1-p\cdot Tq)/4$. The request encodes the frame and the public tag selects a member. The local count specifies the instrument. The encoding reuses sharp request addresses.

At the next question the peer receives a tag in the same frame or in a frame changed by the first label of a neighbour. Retain the new turn and ask two successive sharp questions. Resume the ordinary signed reset through coverage. The reader needs one turn between the sharp questions, alongside the previous reply. After the first sharp answer the product control needs only the pending direction. [The service](../janus_exchange/law.py) still closes on the same origin sets.

## 2a · Observer measurements and effective fields

Given the retained turn $R$, draw a fresh fair direction for the first sharp probe $u$. Its sign $a$ is fair. Use $-aR^{-1}u$ as the second input and ask $v$. The ordinary sharp response gives

$$
\Pr(a,b\mid u,v,R)=\frac{1-ab\,u\cdot Rv}{4}.
$$

The second preparation uses the first answer. These are successive measurements at one home. They provide no test of separated entanglement. With independent uniform native questions, the mean of $-ab\,u\cdot Rv$ is $1/3$ by the second moment of the twelve directions. If fresh directions $p,q$ are both assigned before either question, and their sharp draws are independent, averaging first over $u$ then $v$ gives $-p\cdot Rq/9$. The control uses the tag as $p$ and sets $q=-R^{-1}p$, attaining the maximum $1/9$.

### Why the changed answer has these probabilities

Require mixtures giving identical statistics for every sharp pair to give identical joint probabilities. This is an extra design condition. The uniform mixture of product pairs $(-Rk,k)$ over native $k$ has fair singles and correlation $-u\cdot Rv/3$ since the twelve outer products sum to $4I$. These are exactly the statistics of one third retained turn and two thirds independent uniform directions. The latter give each tag probability $1/4$. Equating the two predictions forces

$$
w(T\mid R)=3\,\frac1{12}\sum_k\frac{1+Rk\cdot Tk}{4}-\frac12
=\frac{1+\operatorname{tr}(T^tR)}4.
$$

The service uses the product probabilities on the left. An independent reader counts fixed vertices of the relative permutation. Identity gives one. Half turns give zero and third turns give $1/4$. A turn fixing two vertices gives $(3+\sqrt5)/8$ or $(3-\sqrt5)/8$ according to whether a moved vertex goes to a neighbour or a more distant vertex. Across the sixty options the multiplicities are 1, 15, 20, 12 and 12. The tests check all 900 rows. Each row is positive or zero, sums to one and agrees in the reverse direction. Thus the given mixture condition holds also for arbitrary mixtures of these products and turns. Indeed the formula on each input is one fourth of one minus the contraction of the sharp correlation matrix with $T$.

### How many memories?

Suppose the memory includes everything used to predict the later signs apart from the new questions and fresh independent draws. For each fixed memory and first question $u$, suppose the sign correlation is linear in $v$ with coefficient of norm at most one. This follows for a second sharp service on a direction prepared before seeing $v$, allowing mixtures and dependence on $a$. At $v=R^{-1}u$ the correlation is $-1$. Every memory reached with positive probability from $R$ must saturate this bound. Its coefficient must therefore be $-R^{-1}u$. Two distinct turns differ on some native $u$, so cannot share a memory. All sixty are reachable with positive probability over the openings. The frame and tag attain the bound. This counts predictive alternatives, including any accessible history. It charges no extra register when the answer is already available in the book.

## 2b · Shared predictions

Observers 0 and 19 or 0 and 79 agree on all opening reports. Read the next three reports at their receiving peers. The audit reconstructs the independent tickets, compares every delivery through the last page and repeats the first seed in each condition under all three orders. The 480 settlements give the following counts. A copy means that the second tag has the same index as the first, even when its meaning changes.

| Homes | Memory | Question | Copies | Predicted fraction | Forbidden copies if copied blindly | Sharp score |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 20 | Turn | Same | 1200/1200 | 1 | 0 | 0.34200 |
| 20 | Product | Same | 561/1200 | 0.50000 | 0 | 0.10671 |
| 20 | Turn | Changed | 389/1200 | 0.30444 | 173 | 0.33433 |
| 20 | Product | Changed | 333/1200 | 0.28447 | 56 | 0.12325 |
| 80 | Turn | Same | 4800/4800 | 1 | 0 | 0.33634 |
| 80 | Product | Same | 2459/4800 | 0.50000 | 0 | 0.10822 |
| 80 | Turn | Changed | 1416/4800 | 0.29680 | 646 | 0.34013 |
| 80 | Product | Changed | 1386/4800 | 0.28349 | 243 | 0.11699 |

No forbidden tag arrived. Under independent ideal tickets, condition on the complete openings for the copy fractions, then on both reports for the sharp scores. Thus a neighbour choosing the next frame introduces no unaccounted dependence in either bound. For 16 comparisons the simultaneous 95 percent Hoeffding radii are $\sqrt{2\log(640)/N}$ for the scores and half that for the copy fractions. The score radii are 0.10378 and 0.05189 respectively, rounded up. Both sizes distinguish the turn scores from the product ceiling. The changed copy fractions alone leave the two mechanisms tied. The seeds define deterministic replays. Counts order questions without calibrating a duration. The supplied equivalence, the sharp preparations and the choice of new memory leave the general conditioning premise open.

## Replay

~~~sh
python -B -m model.candidate_laws.janus_balance.relation_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_relation.py
~~~
