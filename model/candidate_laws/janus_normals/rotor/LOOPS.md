# Can each turn start after its signal arrives?

**Janus Normals · oriented service · 2a and 2b.** A full turn between the first two answers at each home leaves **zero time for travel** around the [five-home circuits](EARLY.md) if each signal is launched at the author's first mark and a turn must wait for both inputs. This holds even with different clock origins and rates. A comparison defined by a table of already delivered answers remains possible. The [arrival control](ARRIVAL.md) changes one comparison and leaves time for travel. The final law remains open.

[Plan](LOOP_PLAN.md) · [Reading](loops.py) · [Conditional preparation](positive.py) · [Counts and digests](loops.jsonl) · [Checks](test_circuits.py)

**Which event launches the signal?** The [transaction](../return_net.py) already lets the questioner compute the product before the author receives confirmation. Assigning the launch to the completed page is an additional premise. The calculation below tests it. It cannot exclude travel that took place before commitment. The [earlier availability test](ARRIVAL.md#what-if-the-questioner-can-use-the-product-immediately) and the [new challenge](CHALLENGE.md) distinguish those orders.

## Five early uses on the same opening

Home 0 receives the first answer from 8 and can use it in writing its second answer. On the same opening, the circuit $0\to4\to12\to16\to8\to0$ permits the same inference on all five links when all five first tags are positive. Keep only such cases, requiring all five consecutive pairs of signed first directions to be oblique as well. Choose these cases **before** reading the second answers. Use every disjoint circuit found in the early test. This prevents combining different openings into an apparent loop.

Let $b_j$ be the time of home $j$'s first reply in a proposed timing account. Suppose its first two intervals are both $a_j>0$. Allow different $a_j$ and arbitrary offsets. At $j$ a steady turn through angle $\alpha$ takes one local interval. The turn under test begins at $s_j$ and ends at the second answer. Its inputs are the local first answer and the first answer from the preceding home $i$. For a signal taking $d_{ij}\ge0$ to arrive, write

$$
 s_j\ge\max(b_j,b_i+d_{ij}),\qquad
 q_j=(b_j+a_j-s_j)/a_j\in[0,1].
$$

Then the early angle is $\alpha q_j$. The late comparison has a full local interval starting at the second answer. Summing once around the circuit gives

$$
 \sum d_{ij} \le \sum(s_j-b_i)=\sum a_j(1-q_j).
$$

If every $q_j=1$, positive travel is impossible. The calculation uses positive dependencies only. An unasked question need never travel. Preparing the detector before intake, a different rate, extra complete turns and an immediate lookup at the readout would change the argument.

## Read the two phases independently

At home $j$ let $v$ be the incoming direction, $p$ its first direction, $r$ its second and $t$ its third. All are question directions multiplied by the recorded product of the two signs. Write $g$ for the sign of $v\cdot p$. A fresh uniform question has second moment $I/3$. For the [oriented turn](SECTORS.md) through angle $\theta$, the expectation of the signed answer is one third of the turned vector. The transverse component therefore gives a sine detector

$$
 Z(v,p,r,g)=\frac{3g}{4/5}(v\times p)\cdot r,\qquad
 \mathbb E Z=\sin\theta .
$$

Read $Z(v,p,r,g)$ early and $Z(r,p,t,g)$ late, keeping the **first** sign $g$. Skip the late estimate for a parallel or antiparallel middle direction since the cross product carries no angle. Keep those trials in the early estimate. The two determinant magnitudes for nonzero readings are $\sqrt{(2/5)(1\pm1/\sqrt5)}$. The reader stores five bins in increasing order of the signed determinant. The [independent calculation](test_circuits.py) integrates the sign tables over every request and checks the orientation against the real atlas.

The tested clock hypothesis assigns one common $0<\alpha\le\pi/2$ per local interval. It uses no extra windings or phase offsets. The phase before a question must be independent of that fresh question and private draw. Condition on all inputs to the stage being read. The disjoint homes have independent fresh draws in that stage under the preparation model. Dependence between the early and late estimates is allowed. At sample size $n$ use half-width $(3\sqrt5/2)\sqrt{2\log(320)/n}$ from the range of $Z$ and a union bound over the eight estimates. This gives simultaneous 95 percent intervals for the averages of their conditional means. A selector using later outcomes or a common source of request noise could invalidate them.

## Which preparations distinguish the clocks?

The ordinary openings are the reserved [early input panels](EARLY.md). Their first tags are fair. For additional precision, the [conditional preparation](positive.py) fixes the orientation of each first pole so that the second report is positive. Both signs can flip together. The unsigned line, tie bit, request and first signed direction stay unchanged. This supplies the condition at opening and then runs the full service. The conditioned releases have new seeds. They test consequences of the service and do not estimate how often a circuit occurs naturally.

| Homes | Preparation | Complete circuits | Early count | Early mean | Late count | Late mean |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | Ordinary | 32 | 160 | 0.6322 | 135 | 0.5110 |
| 20 | Positive tags | 394 | 1970 | 0.5629 | 1617 | 0.6338 |
| 80 | Ordinary | 323 | 1615 | 0.5479 | 1330 | 0.6112 |
| 80 | Positive tags | 19767 | 98835 | 0.5908 | 82377 | 0.5949 |

All eight intervals cover $\sin(\pi/5)$. The exact service makes both turns through $\pi/5$. Treating the late turn as one local interval in this clock model forces the same full interval for the early turn. The sine is strictly increasing on the specified domain. Equality in the mean with the maximal sine forces equality almost surely.

On the conditioned 80-home sample the early lower endpoint is above 0.5545 and the late upper endpoint below 0.6347. Even if only one of the five homes per circuit had zero early turn and the others had full turns, the early mean would be at most $4/5$ of the late mean. That alternative fails. It is the relevant discrete test when the [allowed responses](README.md) are the identity and the forward turn. Finite samples cannot exclude an arbitrarily small reduction in a continuous turn.

## What room remains for travel?

Within each selected circuit let $D=\sum a_j(1-q_j)/\sum a_j$. This counts time up to joint processing, including any wait. Average $D$ equally over selected circuits. For equal interval lengths within each circuit, concavity gives $\mu_E\le\sin(\alpha(1-\bar D))$ for the mean early sine. For arbitrary lengths, at least one $q_j$ per circuit is at most $1-D$. Bound the other four sines by $\sin\alpha$ and apply the same concavity to the remaining term. Hence

$$
 5\mu_E\le4\sin\alpha+\sin(\alpha(1-\bar D)).
$$

Insert the lower endpoint for $\mu_E$ and the upper endpoint for $\sin\alpha$ clipped to one. Inverting the sine on the specified quadrant gives upper bounds on $\bar D$ of **0.1450** with equal lengths and **0.6559** with arbitrary lengths on the conditioned 80-home panel. The other three panels give no useful arbitrary-length bound. These fractions refer to the proposed local clock interpretation, with no measured unit in seconds.

## Replay

Both [collectors](EARLY.md#replay) check complete releases against independent settlements. The records include the first seed, count, tag condition, full panel digest and circuit counts in order of failed tags, aligned inputs after the tag check, and accepted circuits.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals/rotor
python -B -m "$m.loops" "$OPH_REPLAY_KERNEL" | diff "$d/loops.jsonl" -
python -B -m "$m.loops"
~~~
