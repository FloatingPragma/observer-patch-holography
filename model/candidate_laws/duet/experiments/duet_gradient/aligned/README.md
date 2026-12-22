# Can one comparison set all the clocks?

The integer comparison is deterministic given the bills. Clock frequencies are conditional on Duet’s Born probabilities and measurement updates.

**Yes for the extra price on this graph.** In Duet Gradient with aligned clocks, all 20 homes can agree on the differences after any held change of inventory. Four controlled releases let the other homes weigh the transfer without either endpoint's clock. In releases with ordinary proposals they resolve only two out of four amounts. The price rule is a design choice. The final law remains open.

[Plan](PLAN.md) · [Rule](law.py) · [Controlled releases](run.py) · [Independent solve](read.py) · [Integer checks](test_alignment.py) · [Ordinary proposals](FREE_PLAN.md) · [Motion test](MOTION_PLAN.md)

## 1 · Substrate

Use [Gradient's work record](../README.md) on the complete level 0 sphere, now with $Q=300$ parts to a half. After a change, hold the inventories fixed while the homes clear the work record and publish their prices. In the controlled comparisons there may be several payments before a publication. The service uses the previously posted prices for every approval. It supplies complete face sweeps, a test of groups of three faces and a final exchange. It requires the signed faces to be stable during this service. This arrangement leaves the problem of unscheduled publication open.

### Why 300 parts?

For any integral inventory change $u$ of sum zero the desired work record $F_*$ solves

$$
DF_*=Qu,\qquad C^tF_*=0 .
$$

The incidence matrix $D$ has rank 19 by connectivity. Orient the faces coherently to get $B$ from $C$ by column signs. Each edge occurs twice with opposite signs. The matrix $B^tB=5I-A$ is the Laplacian of the connected dual graph with adjacency $A$. Thus $B$ has rank 11. Since $DB=0$ and there are 30 edges, the two conditions specify one vector. It lies in the image of $D^t$.

The [integer check](test_alignment.py) constructs a matrix $Z$ and verifies $DZ=60D$ and $C^tZ=0$ exactly. The floating solve only proposes the integers. Every integral $u$ is a sum of integral transfers on a spanning tree, so 60 parts suffice. Some entry of $Z$ is a unit. Uniqueness for that single transfer forces any such denominator to be a multiple of 60. Two exact successive five-way divisions of one half require a multiple of 25. Together they require at least 300.

### Where a single face stops too soon

With those parts, $F-F_*=Bz$ for some integral $z$. In fact each edge gives the difference of adjacent face values, so fixing one to zero makes all integral. At a stop of the single-face rule, $|(5I-A)z|\le2$ componentwise. If $z$ is nonconstant, each face attaining its maximum has at least three neighbours at that maximum. Otherwise three or more unit differences already exceed two. The minimum satisfies the same bound.

The check visits all 4094 nonempty proper subsets of the twelve faces. Any subset with at least three internal neighbours per member has size at least six. There are exactly twelve of size six, each with internal degrees $5,3,3,3,3,3$. Thus the minimum and maximum each occupy six faces, and two outside neighbours at the rim force the gap to be one. Up to an additive constant $z$ is an indicator of one of these twelve sets. The squared residual is ten, one for each crossing edge.

A correction on any two faces with integral coefficients $a,b$ has squared norm at least $5a^2+5b^2-2|ab|\ge4(|a|+|b|)$. Its doubled inner product with the stalled record is at most $4(|a|+|b|)$. No such correction strictly reduces the norm. This includes a single face.

Of the 60 paths of three faces with nonadjacent ends, each stalled record admits an oriented boundary $b$ with $|b^t F|=6$ and $b^tb=11$. Subtracting $b$ with that sign reduces the squared norm by one. Further single-face decreases cannot reach another false stop, since $F_*$ is orthogonal to the residual and every false stop has the same cost. Therefore approved sweeps and at most one such triple suffice. The lower bound concerns strict descent on integral combinations of faces. It leaves other repair principles open.

### Publishing the comparison

Each home starts its price at zero. In a round it takes the maximum of its previous price and each neighbour's previous price plus the signed difference on their contact. Each path sum telescopes because $F_*=D^t P$ for a potential $P$. After 19 rounds every pair is connected by a simple path of at most that length. The result is $P-\min P$. This is the least nonnegative solution. Write $\phi$ for these prices divided by $Q$. Then

$$
DD^t\phi=u,\qquad \min\phi=0 .
$$

The additive normalization is chosen so that no hand runs faster from this extra price and at least one is unchanged. The solver in the [reader](read.py) works directly from the stated endpoints and graph. The repair uses only the contact differences in these exchanges. A common publication and the graph are supplied. The round count measures no elapsed time.

## 2a · Observer measurements and effective fields

A home now uses its posted price on **every** question. At any matched incoming hand the additional price multiplies the personal ready probability by $\exp(-\phi_i/32)$. In the upper doublet at the floor the unpriced rate is $p_*=\exp((\sqrt5-3)/32)$. The upper sector is preserved by the port turns and by readiness. A receiving single can leave it on analysis. We never apply this calibration to that single.

For the first two controlled releases a sign went from 0 to 6 while its opposite remained at 4. In the other two, reserve alone crossed directly or via 1, 5 and 15. The sweep order was chosen by searching for a stall. The first three preparations needed the triple 1–0–10 with inner product 6. The detour needed none. All four returns used a triple with inner product −6. Every price returned to zero before the remaining signs cancelled.

### What the clocks establish

At a fixed hand the ratios of the personal rate to its bare calibration agree across partners. A product of such relative rate ratios around a loop is one. The additional factor on the ready amplitude is a common scalar $\exp(({-1}/2+i)\phi_i/32)$. It drops out of relative phases on that answer. On a wait the level weights change differently. For two upper hands the probability of joint approval includes **both** personal factors. A face includes five. None of these facts equates the personal count to the duration of a journey.

## 2b · Shared readings

Only 25 contacts avoiding both endpoints enter the measurement. On each, collect 8192 pairs of answers. Predict the amount on 0 through 32 from a single total of 409600 personal replies per release. Each row then predicts a new face measurement on 5, 10, 14, 15 and 19. The reader receives neither the posted prices nor the route.

| Preparation | Ready | Inferred halves | Misses out of 60 | Bare price misses | Incoming difference misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Vacancy | 355572 | 12 | 0 | 55 | 55 |
| Double | 355045 | 12 | 0 | 55 | 55 |
| Direct payment | 355739 | 12 | 0 | 55 | 55 |
| Detour | 354769 | 12 | 0 | 55 | 55 |

At twelve halves the predicted mean is 0.8673744. The Hoeffding half-width is 0.003182 across four totals with error budget 0.002. At the five face homes the additional prices are 3.8, 4.8, 4.2, 5.4 and 3.8 halves. The 200 individual contact checks reuse the totals. The 40 held-out face proportions use fresh blocks of 4096 questions before and after the return. The [exact intervals](read.py) use tail 0.008/600. All 40 include their predictions. The bare model uses the actual local reserve alone. The comparison with a contact price uses only the positive part of the final incoming difference on each pair and no extra face price.

### Ordinary proposals between publications

With [no inserted probes](FREE_PLAN.md), there were 4916 publications in 2048 complete releases. Of these publications 1665 needed a triple. The first change took the sign from 0 to 6 in 492 releases. Twelve of these offered no eligible question before the next change. The remaining 18 homes have upper hands at the floor in this interval. Eligibility is decided before any personal reply. These homes use all their answers on ordinary meetings excluding both endpoints. Service questions are separate.

| Crossing in halves | Marked of 512 | Ready / answers | Compatible halves | Gain over a fitted common rate in nats |
| ---: | ---: | ---: | --- | ---: |
| 0 | 120 | 20408 / 20914 | 0 | −0.16 |
| 1 | 121 | 16492 / 17058 | −1, 1 | 2.57 |
| 2 | 116 | 24209 / 25290 | 2 | 4.53 |
| 3 | 135 | 18017 / 19054 | 3, 4 | 13.56 |

The [reader](score.py) gets the clock words only. It tests every integer from −4 to 4, using the least nonnegative normalization separately for each direction. For a fixed rival the product of its next-answer probabilities divided by the true ones has conditional mean one at each scored step. Skipping predictable terms preserves this property. Stopping at the next change, including the terminating replies when eligible, gives expectation at most one by truncation and Fatou's lemma. A ratio above 3200 against the truth has probability at most 1/3200. The union over four preparations and eight rivals gives 0.01.

The separate spatial test uses the recorded payment to fix a single prediction per preparation. Dividing by the best constant-rate likelihood can only reduce the ratio relative to any fixed common null. Only the three-half row clears $\log(400)$, with error budget 0.01 over these four tests. The data distinguish the amount from nearby integers and the pattern from a freely fitted uniform rate with different precision.

The response is to **changes** since opening. A stock present from the beginning with no transfers gives zero extra delay. A material instrument reading the same reports explains all the clock comparisons. Physical distance, passive attraction and a common proper time for independent instruments each need a further comparison.

The [motion comparison](MOTION.md) tests the missing direction. Among 726 departures from 5 after a payment, only 260 went to the slower home. The personal approval rule accounts for that preference.

## Replay

The [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72) ran the OPH Python extension. Windows and Linux reproduced the same decompressed bytes. The [controlled books](aligned.gz) have SHA-256 `6d420403818d57bd72e4e6bce0f7a3771d8d2b91eca49f78e82c4d5d4ad5dde6`. The [ordinary releases](free.gz) have SHA-256 `a94e0f03f629756e6ea0fa18d736fea96007f99bde5a2bfa68104ad1ff64842c`. The latter retain the scored personal words and a digest over all twenty delivered books per release. The [generator](free.py) repeats every question including waits and checks the full delivery by that digest.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_gradient.aligned.run 4
python -B -m model.candidate_laws.duet.experiments.duet_gradient.aligned.read
python -B -m model.candidate_laws.duet.experiments.duet_gradient.aligned.free 8
python -B -m model.candidate_laws.duet.experiments.duet_gradient.aligned.score
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_gradient
~~~
