# Can fresh signs preserve a comparison across sharp resets?

**Three individually fair pulses can carry two comparisons between successive reports.** On 80 homes these comparisons predict a later product score of .04433. The coupled reading is .04309 against .00120 for independent pulses. The next question changes with the pulse, which accounts for the effect.

[Plan](PAIR_PLAN.md) · [Service](routed.py) · [Reader](pair_trial.py) · [Receipt](paired.json) · [Tests](test_paired.py) · [Independent pulses](ROUTED.md)

The [next comparison](DRIVEN.md) lets a reported answer affect another route at a fixed question.

Experimental variant of alternating Janus Balance. Janus is the reference candidate and the final law is unknown. This is a finite test of interaction and memory for OPH-04 and OPH-11. It keeps the contact chart, opening, two types of question and [alternating instrument](PROOF.md). The change is in how three first pulses share one fair choice.

## 1 · What information can survive?

Each home $h$ sends three replies. Write $x_{hj}$ for the first sign in the reply facing $j$. For each gateway read

$$
b_{hj}=\prod_{k\sim h,\ k\ne j}x_{hk}.
$$

The direct delivery contains the entire triple. The receiving home can read this comparison even though it refers to the other two gateways. The three comparisons multiply to one. They identify the three first pulses up to a common flip. These are all the distinctions immune to that flip.

Suppose we want one report of memory, one incoming comparison per neighbour, nonzero coupling to the neighbours and a binary linear change respecting cyclic gateway order. In bits, where a minus is one, the output lies in the even subspace of three bits. A cyclic map from three bits to this subspace sends the first basis vector to one of three nonzero even vectors. The other images are its rotations. Thus the neighbour contribution consists of the sums of the other two bits, up to rotation. Feedback from the home's own previous even triple can be zero or any of three rotations by the same argument with the three nonzero vectors. Each of the twelve maps uses identical settings at every home.

The [exact ranks](test_paired.py) on the 20-home chart are shown below. The input space has dimension 40. Changing the rotation on another report cannot bring back information already lost on the first one.

| Neighbour turn | No feedback | Same gateway | One turn | Two turns |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 36 | 28 | 36 | 36 |
| 1 | 36 | 36 | 28 | 36 |
| 2 | 36 | 36 | 36 | 28 |

On 80 homes all three maps without feedback have full rank 160. None with feedback does. A search on only the larger chart could miss the loss on the smaller one.

### A reversible choice

Use the unrotated comparison and keep one earlier triple. Denote by $t$ a local report index, starting at zero. All neighbour values at $t$ are delivered before the next report. Put $b^{-1}=+1$ and open independently as in the [original experiment](ROUTED.md). Calculate

$$
s_h^t=\prod_{k\sim h} b_{kh}^t,\qquad
b_{hj}^{t+1}=b_{hj}^{t-1}s_h^t b_{jh}^t .
$$

The new triple is even. For each new word draw one fair sign and multiply all three new comparisons by it to make the three first pulses. Reading back the other two pulses gives the intended comparison at every gateway. Each pulse considered alone is fair given the entire past. This is the only distribution on the two compatible triples with a fair marginal. Sharp resets, product probabilities, routes and settlement stay as in the ordinary service. A single route has its old law, including the [count prediction](STOP.md). Distinct routes need no longer be independent.

The same equation recovers the earlier triple from the two later ones. This is reversibility of a specific comparison across consecutive sets of reports. It does not reverse a private draw or recover an erased input direction from a sharp measurement. The lower bound concerns only the uniform linear class above. Two reports suffice in this class, with no claim of minimality for arbitrary memory bits or nonlinear rules.

A single last reading can lose most of the opening. The ranks from the opening to the last comparison are 4 out of 40 on 20 homes and 56 out of 160 on 80. Every pair of consecutive readings has full opening rank. The check uses exact elimination over binary vectors.

## 2a · A test with the first pulses hidden

A comparison could be copied faithfully without influencing a later answer. At a home select two weak requests before drawing their new pulses. Call their *predicted* pulse product $B$, computed from the opening by the reversible equation. For each take the sign product $w$ in its reply and $w'$ in the following reply along that route. Set $Y$ to the product of all four. This reader sees neither the selected pulses nor the settings of the following replies.

Write $m$ for the current expected weak product and $d=M\cdot M$. For a negative first pulse the next request is weak. The [update](law.py) gives

$$
E[ww'\mid x=-1,\text{past}]
=\sum_{i=\pm1}\frac{1+im}{2}i\frac{m+id}{1+im}=d .
$$

For a positive pulse the next request is sharp and its fresh uniform direction averages to zero. The two routes have independent product tickets once the first pulses are fixed. In the coupled service both pulses are negative with probability $(1+B)/4$. In the independent control that probability is $1/4$. Thus with $c=d^2/4$,

$$
E[B(Y-c)\mid\text{past}]=
\begin{cases}
c & \text{coupled},\\
0 & \text{independent}.
\end{cases}
$$

This prediction uses no fit or learned catalogue. The first signs control which question comes next. A dependence due to that selection is exactly what is being tested.

The [reader](pair_trial.py) uses the first 36,000 eligible pairs on each arm. At emissions 2, 4, 6 and 8 it takes the first two weak requests in gateway order when available. It uses no outcomes to select pairs. Every possible $B$ in these windows depends on at least one opening at the full contact distance of the emission number. A change to that opening may also change eligibility. The forecast is conditional on eligibility. An intervention could change the selected pair.

Within a window, expose one pair at a time. The outgoing routes are disjoint as directed contacts. The next requests and products use distinct indexed tickets. The next first pulses can be left hidden because they do not choose their own products. Between windows reveal the intervening records. Each centred score then has conditional range of length two under the ideal ticket assumption. The conditional Hoeffding bound iterates over selected pairs, with simultaneous radius $\sqrt{2\log(80)/36000}$ for two means. One can extend the bookings indefinitely for this bound, taking failure if the registered bookings run out.

| Service | Prediction | Measured | Simultaneous 95 percent interval, rounded out |
| --- | ---: | ---: | ---: |
| Shared flip | .04433 | .04309 | [.02748, .05870] |
| Independent | 0 | .00120 | [−.01440, .01681] |

The intervals separate. The [counts](paired.json) give rows for $B=-1,+1$ and columns for $Y=-1,+1$ in that order. Both services have the same single-route conditional instrument. Conditioning on both next request types would remove the dependence through their choice for the given past wherever both services allow that choice. In particular with two weak successors the conditional product mean is $d^2$ in either service. With a uniformly averaged sharp successor it is zero.

## 2b · What home 0 can check

All homes receive the opening by settlement. Home 0 can compare a forecast from those opening reports with the later direct receipts from its three neighbours. It need not reconstruct all later replies. Multiplying the three incoming updates cancels the three outgoing comparisons at $h$ and gives

$$
s_h^{t+1}=s_h^{t-1}\prod_{j\sim h}s_j^t .
$$

This is an exact recurrence for signs on the contact graph. The product at $t$ is read when those three reports reach the receiver. This is a retrospective test withholding later readings. It does not claim that all inputs were available before the actual receipt.

| Homes | Emission | Withheld home | Contact distance | Releases per arm | Coupled errors | Errors with one opening missing | Independent errors with full opening |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 3 | 16 | 4 | 32 | 0 | 15 | 18 |
| 80 | 8 | 71 | 9 | 192 | 0 | 108 | 96 |

Withholding means replacing the entire first triple at that address by plus signs in the coupled forecast. Exactly two of its independent opening signs enter the prediction. Conditional on the remaining openings both readings therefore have equal probability. No claim is made for a reader who can see subsequent replies as well.

The [replay](pair_trial.py) checks the fresh questions, products, pulses, headers, opening coverage and direct copies. It reconstructs the scheduled comparisons from binary coefficients on the opening and works backwards from the last two triples. It repeats each first booking under all three orders. Each receipt records the native chart digest, seed range and digest of the complete books in seed order.

### A boundary test and a limitation

A further check on these same releases uses the reciprocal comparison $z_{hj}=b_{hj} b_{jh}$. For **any** collection of homes $D$,

$$
\prod_{h\in D}s_h^t=\prod_{hj\text{ crossing }D} z_{hj}^t .
$$

Indeed each home has outgoing product one, and internal edges enter twice after forming the shared comparisons. Here the product on the right counts each crossing once. The cut determines the combined sign. It cannot in general locate the individual differences inside. The whole sphere has product one.

On an edge the update is $z_{hj}^{t+1}=z_{hj}^{t-1}z_{hj}^t s_h^t s_j^t$. Around any closed loop the last two factors cancel at each vertex. The product therefore repeats its opening value, that same value again, then plus one. The reader verifies all singleton cuts and the full loop identity on every coupled release. It checks that the edge signs divided by their predicted loop representative are vertex sign differences, by propagating a sign from home 0 and checking every edge. A [control](test_paired.py) changes the loop data while retaining the singleton identities.

The rapid return of every loop is a limitation of this rule. The comparison dynamics is autonomous and controls the choice of later questions. No measured product feeds back into the comparisons. The effect above admits a complete explanation by that apparatus. The boundary identity supplies no continuous gauge group, physical charge, proper time or stable particle. A stronger interaction test would require sensitivity to a changed measured answer at fixed subsequent settings.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.pair_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating/test_paired.py
~~~
