# Can each home choose its own two frames?

**The turn reading is .995. The largest prediction for the tested endpoint frames is .924.** Even allowing different frames for sending and receiving does not account for the difference under the stated timing and calibration assumptions.

[Plan](FRAME_PLAN.md) · [Reader](frames.py) · [Counts](frames.json) · [Checks](test_frames.py) · [Service](routed.py)

Driven alternating Janus Balance. Janus is the reference candidate and the final law is unknown. This is a finite test of a frame alternative in OPH-07. The [earlier comparison](SAME.md) let one home change its detector for all three inputs together. Now the different senders can have different frames. Even the same address can use unrelated frames for sending on the first report and receiving on the next.

## 1 · What is matched before the answer

Use only the opening pair comparisons $b_{hj}$ of first pulses. They give a reciprocal sign $z_{hj}=b_{hj} b_{jh}$. A home emits three independent fair first pulses on opening. Given its comparisons, the triple is still equally likely to be $b$ or $-b$. These remaining flips are independent between homes. They select which next questions are sharp. The opening products are independent of all those first pulses.

The 20-home contact chart has 30 simple cycles of length eight. Keep only the ones with negative sign product. This choice uses none of the remaining flips, products or fresh ports. Each retained cycle gives two cycles between the two reports. Starting with either of its two alternating sets of vertices as senders, read the directed edges from that set to the other four receivers. Every edge goes from an earlier report to a later one. Traversing the cycle for comparison does not imply a directed causal loop.

For each directed edge use weight $n_{hj}$ equal to the number of retained cycles through its underlying edge. With both alternating choices each of the two directed edges is counted exactly once per cycle. The measurements can overlap. They are never counted as independent repeats.

## 2a · What the receivers read

Write $g=1/\sqrt5$ for the opening mean, $L$ for the forward weak map and $M$ for the [weak axis](PROOF.md). Put

$$
T=L u_1-\frac{g}{d}M,\qquad d=M\cdot M,\qquad
r^2=|T|^2=(1-d)(1-g^2/d),\qquad C=r^2/6.
$$

After an opening product $i$ the transverse part of the input is $T/(1+ig)$. Its mean is $T$ by the two weights $(1+ig)/2$. The [turn](DRIVEN.md) reverses just this part. On each continuation read zero for weak. For sharp, read $(u_q\cdot T)w$ with $q$ the requested port and $w$ the new product. Denote the reading by $Y_{hj}$.

The twelve directions average $u_q u_q^*$ to one third of the identity on the response span. The projection therefore removes the longitudinal part in expectation. With half the continuations sharp, the conditional means given the comparisons are $C z_{hj}$ for the turn and $C$ for the control. The conditional second moment is $C$ in either case.

The rival can choose frames with access to **all** the opening comparisons. On a given booking its normalized prediction for the directed comparison is
$E[Y_{hj}]/C=f_h\cdot k_j$ for unit vectors $f_h,k_j$. For rotations about the calibrated weak axis this follows from the same calculation with the relative transverse angle. The scalar product family allows arbitrary real dimension. It includes a separate binary choice of half-turn at every end.

## 2b · A limit on independent frames

On a retained cycle let the eight vectors in alternating order be $v_i$. Absorb successive edge signs into the vectors. Their sign product is negative, so the final link has the opposite sign. The aligned sum has the form

$$
\sum_{i=0}^7 v_i\cdot v_{i+1},\qquad v_8=-v_0.
$$

The shift with this end condition has eighth power $-I$. Its symmetric part has largest eigenvalue $\cos(\pi/8)$, since the eigenvectors in the index coordinate are the eight geometric sequences with ratios $\exp((2j+1)\pi i/8)$. Apply the bound to each component. The eight norms are one, hence the sum is at most $8\cos(\pi/8)$. This applies separately to both lifts without requiring the same sender and receiver frames.

Consequently the weighted reading

$$
S=\frac{\sum n_{hj}z_{hj}Y_{hj}}{C\sum n_{hj}}
$$

has conditional expectation at most $\cos(\pi/8)$ for every such assignment. In the actual turn model its prediction is one. In the control the prediction is the measured weighted mean of $z$. The proof uses a sum over cycles, but the statistic requires only one fresh reply on each counted directed route.

### Conditional errors

Freeze the comparisons, weights and any rival frames before drawing the remaining independent flip at each home, opening products and following ports and answers. Use the same sharp selection and calibrated second moment in the rival. Conditional on the flips the product and question tickets are independent by directed route. Given a sender's flip, each outgoing mean is either zero or twice its mean before that flip. Its deviation from the latter has magnitude at most $C$. Thus covariances between different outgoing readings of the same sender are at most $C^2$ in magnitude. Different senders have independent draws. This concentration argument does not cover a detector selecting frames after seeing the reserved draws.

The absolute centred bound for an entire sender is at most $B=(r+C)\max_h\sum_j n_{hj}$. A total variance bound is $V=C(1+2C)\sum n_{hj}^2$, using at most three terms at each sender. The [plan](FRAME_PLAN.md) gives the conditional Bernstein radii for the two means. The receipt stores the total weight, squared weight sum, signed weight sum, largest sender weight and unnormalized score numerator in each batch. Score triples $(a,b,c)$ stand for $(a+b\sqrt5)/c$.

| Service | Total weight | Prediction | Measured | Simultaneous 95 percent interval, rounded out |
| --- | ---: | ---: | ---: | ---: |
| Turn | 494,656 | 1 | .99494 | [.95257, 1.03731] |
| Control | 492,000 | −.00135 | .00077 | [−.04162, .04317] |

Both predictions pass on the fresh releases. The turn lower endpoint exceeds $\cos(\pi/8)=.92388\ldots$. The weights count appearances in lifts, not samples. Each arm uses 2,048 complete releases with 20 homes. The [checks](test_frames.py) independently enumerate the cycles, check the two alternating lifts, calculate the native moments and replay all books. The first release of each 256 repeats under all three orders.

This excludes the calibrated endpoint-frame explanation with the stated timing and noise assumptions. Assigning a separate turn per **contact** still reproduces all the reports. The binary sign is explicitly used by this repair. The result establishes a distinction observable in fresh readings between this rule and the family of frame choices. It supplies no measured Lie algebra action, metric transport, continuum curvature or gravity.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.frames
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating/test_frames.py
~~~
