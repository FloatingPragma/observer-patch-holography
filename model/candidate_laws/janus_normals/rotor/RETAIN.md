# Keep the input to the second comparison

**Janus Normals · retained input · 1, 2a and 2b.** A home can preserve its raw reference through the turn using every opening. It keeps the direction it actually used. This removes the [witness selection](RING.md), early questions and sign conventions from the experiment. The interval concerns the turn before the next read. The final law remains open.

[Plan](RETAIN_PLAN.md) · [Local operation and reader](retain.py) · [Records](retain.jsonl) · [Checks](test_retain.py)

## 1 · One choice of memory

On 80 homes, 8 sends its first signed answer to 0. Home 0 reads that direction on the second question. Which direction should it remember for the last comparison with 8?

Keep all the [ordinary contacts](../RETURN.md), order constraints, private probes, independent questions and reports. The first page at each home is unchanged. Use the incoming first direction $u$ on a return, and the home's own first direction $p$ otherwise. Call the second signed answer $r$. Use the [positive sign table](README.md#which-rule-do-the-homes-run) about $u$ on $r$ for the last answer. In the matched control remember $p$ instead. The rule uses the same records and sends the same number of pulses. Only the remembered axis changes. It never needs a fitted frequency.

### What forces this choice?

The mean second direction on all openings at fixed $u$ is $u/3$. Indeed the six independent question lines have second moment $I/3$ and the ordinary probe gives the projection of $u$ on the question. A nonidentity rotation preserving this mean must have axis along $u$. This implication requires a common rotation for every middle direction at a fixed input. A switch depending arbitrarily on the outcome can violate the hypothesis.

Now require a unit response, preservation of the projection on $u$ and the [restrictions on the two tie planes](README.md#integer-check). On oblique pairs the finite enumeration leaves only identity and two opposite turns. A common nonidentity rotation and the chosen positive sense select

$$
F_u r=c r+s(r\times u)+(1-c)(u\cdot r)u,\qquad
(c,s)=(\cos(\pi/5),\sin(\pi/5)).
$$

On parallel inputs this fixes the answer direction too. The apparatus and the sense of the turn are design choices. The constraint identifies the response in this class. It does not identify a unique repair law.

### How many answers must memory distinguish?

Fix the middle direction $r$ and allow every last question. The antipode $u=-r$ is impossible. The other **eleven** inputs give distinct vectors $F_ur$, hence distinct verdict probabilities on the spanning question set. Here is a direct count.

The axial case is the only one with unit projection on $r$. For the others put $x=u-(r\cdot u)r$ and $d=1/\sqrt5$. On the plane perpendicular to $r$, the output is $s(r\times x)+(1-c)(r\cdot u)x$. For fixed $r\cdot u=\pm d$ this map is invertible. For opposite signs a collision would require $s|x-y|=(1-c)d|x+y|$. The two projected pentagons interlace on one circle. Their smallest separation is $\pi/5$, so $|x-y|\ge\tan(\pi/10)|x+y|$. But $(1-c)/s=\tan(\pi/10)$ and $d<1$. A collision is impossible.

Thus if $r$ is supplied, a deterministic summary of the earlier input with no later access to it needs eleven distinguishable values. Numbering the allowed directions at each $r$ suffices. Keeping the original port uses the same four fixed-length bits. This is a bound on a sufficient statistic for the verdict probabilities. It leaves randomized encodings and the cost of the full journal open.

## 2a · What the clock times

Write $Q,w$ for the last question and verdict. Before the last comparison the raw qubit reference at fixed $u$ is $\sigma_u=(I+u\cdot\boldsymbol\sigma/3)/2$. The prediction $\mathbb E[w\mid u,r,Q]=Q\cdot F_ur$ now gives $\mathbb E[w\mid u,Q]=Q\cdot u/3$ on the whole sample. The final question is independent of the retained preparation. The [modular conjugation](RATE.md#which-modular-interval) of this reference gives the same turn at $\pi/(5\log 2)$, about 0.906472. Both observers know the input and can score the pending reply.

There are three different statements here.

* The turn preserves the full conditional reference **before readout**. It moves every oblique direction.
* Recording the new signed direction $wQ$ changes the average to $u/9$, since $\mathbb E[QQ^\mathsf T]=I/3$. Repeating a turn followed by this fresh read contracts a mean by a factor three per read. No nonzero mean can persist under this repeated channel without another operation. The [bound on feedback](FEEDBACK.md) asks what an adaptive question would cost.
* Waiting between messages can leave every record unchanged. Counting this turn does not measure the duration of a wait, establish proper time or identify a particle.

## 2b · Inferring the source without the contact map

The first 256 settled collections at each size supply the training set. Start every home with every author as a possible source, itself included. Eliminate a proposed author the first time its first signed answer is opposite the home's second answer. This is impossible for the true source. Under independent draws an unrelated first answer is uniform and independent of $r$, so the probability of surviving all trials is $(11/12)^{256}$. A union bound over the two spheres gives a chance below 0.000002 of any false survivor. This calculation assumes a single author in the stated input class. A composite of several authors could have the same records.

Each of the 100 homes has one surviving author. The 71 returns and 29 local inputs agree with the separate chart recovered from the incoming prefixes. No forbidden antipode appears on the 737,280 subsequent home readings. This reconstructs an influence under the chosen rule. The contacts supply neither physical distances nor propagation times.

### The pending answers

On each sphere compare the predictions with every home's own sample mean. The intersection column gives the common values allowed by all individual intervals for that sphere. Endpoints are rounded outward.

| Homes | Reading | Estimates | Intersection | Predicted |
| ---: | --- | ---: | ---: | ---: |
| 20 | Second projection | 0.3200 to 0.3461 | 0.2773 to 0.3889 | 0.33333 |
| 80 | Second projection | 0.3241 to 0.3481 | 0.2993 to 0.3728 | 0.33333 |
| 20 | Signed last verdict | 0.1591 to 0.2051 | 0.1362 to 0.2280 | 0.17978 |
| 80 | Signed last verdict | 0.1547 to 0.2085 | 0.1598 to 0.2035 | 0.17978 |
| 20 | Cosine | 0.7653 to 0.8663 | 0.6131 to 1.0170 | 0.80902 |
| 80 | Cosine | 0.7460 to 0.8607 | 0.6820 to 0.9247 | 0.80902 |
| 20 | Sine | 0.5169 to 0.6685 | 0.4168 to 0.7702 | 0.58779 |
| 80 | Sine | 0.5321 to 0.6328 | 0.4539 to 0.7109 | 0.58779 |

The first mean uses $u\cdot r$. The second uses $w\operatorname{sign}(u\cdot Q)$. Its expectation is the mean absolute projection of a uniform question on $u$, divided by three. The two components use oblique middle directions for which a turn is distinguishable. Every sine interval excludes both the identity and the opposite hand.

### Would keeping the home's own first answer work?

Let $a=Q\cdot u$ and $b=Q\cdot F_pu$. On returns use the signed difference $\operatorname{sign}(b-a)(w-a/3)$ with zero weight at equality. Retaining $u$ predicts zero. Retaining $p$ predicts the mean of $|b-a|/3$. The control differs only at the last comparison.

| Homes | Returns | Changed verdicts | Retain $u$ | Retain $p$ | Half-width | Control prediction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 45,056 | 11,476 | 0.00252 | 0.07257 | 0.02074 | 0.07454 |
| 80 | 491,520 | 125,622 | −0.00053 | 0.07461 | 0.00628 | 0.07416 |

The two intervals are disjoint on each sphere. At 0 the verdict changed on 2,144 of the 8,192 returns to 8. At 12 it changed on 2,124 returns to 4. Every local page, every first and second page and every final question and second report agreed across the two runs. Counts of changes require the matched control. They are comparisons of executions. The separate predictions for each service require only the delivered pages.

All 404 intervals cover their predictions at the [planned simultaneous 95 percent level](RETAIN_PLAN.md). This assumes independent opening draws. For a pooled return contrast condition on the first pages and last questions. The private middle lines and answer probes are then independent across homes. Conditioning also on individual oblique membership leaves the last question line fresh for each component test on its own. No independence across the two matched services is needed. The seed schedule and replay digests check reproducibility. They supply no statistical guarantee for a particular generator.

## Replay

Set KERNEL to the [pinned Collider directory](../RESULTS.md#replay). The [records](retain.jsonl) cover the 256 training openings per sphere and each member of the 4,096 and 8,192 test pairs. The two collectors, 0 and the last home, agreed. Each complete Collider digest and all delivered pages matched the separate Python settlement. The three digests in each row cover training, retained input and control. In author order the home rows give the aligned count, four [component sums](RATE.md#replay), the sum of the signs of $u\cdot r$, the signed last verdict sum and the count of changes. The raw counts give the projection coefficients and both verdicts.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals/rotor
python -B -m "$m.retain" "$KERNEL" | diff "$d/retain.jsonl" -
python -B -m "$m.retain"
OPH_REPLAY_KERNEL="$KERNEL" python -B -m pytest -q -W error --confcutdir="$d" "$d/test_retain.py"
~~~
