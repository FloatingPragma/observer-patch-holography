# How many coordinates do the collections require?

**Three suffice and two fail for a precise task.** Give each author a fixed list of real numbers. At each collection, let the receiver decide whose seals have arrived by thresholding one linear combination of those numbers. Three numbers per author reproduce every arrival on both Janus screens. Even if every receiver chooses a different combination and threshold at each collection, two numbers cannot do it.

The same records constrain spacetime. Four events must span three spacelike directions if one Minkowski chart preserves the comparisons in both directions. The three selected layers fit flat spacetime with three spatial dimensions. They also fit a curved surface with two spatial dimensions. These statements have different hypotheses.

This is [Janus v1](README.md), the reference law. The final law remains open. The [reader](fields/dimension.py) and [exact checks](test_dimension.py) concern collections, from the seal at version four onwards. The three initial replies follow different rules.

## 2b · What one receiver can reconstruct

Use the [native replays](CAUSAL.md#repeat-the-measurement) with ready order 2. Home 19 reads the 20-home settlement at seed 1044. Home 79 reads the 80-home settlement at seed 2012. The receiver decodes the contacts from the reciprocal prefixes in its final seals. Ambiguous matches stop the reading. The replay verifies the resulting collections against the actual books at every home. The order here is the one the receiver reconstructs using the delivery rule. Some of these events lie outside its own causal past.

Write $B(i,r)$ for home $i$'s collection at version $4+r$. The integer $r$ labels an entry. For two collections the later one depends on the earlier one exactly when the difference of labels is at least the contact distance between the homes. This follows by induction on the copies. Each new collection reads its own predecessor and its three neighbours' predecessors.

Pick four homes in the order shown. Mark their events at the middle label $m$. For each nonempty proper subset of the four marks there is a home whose collection at $m+l$ depends on precisely those marks among the four. The same home's collection at $m-l$ precedes precisely those marks. In the table, singles are in mark order, pairs in lexicographic order of positions and triples in order of the **omitted** position.

| Homes | $m$ | $l$ | Marks and singles | Pairs | Triples |
| --- | ---: | ---: | --- | --- | --- |
| 20 | 3 | 2 | 0, 10, 13, 14 | 1, 2, 5, 12, 11, 15 | 19, 9, 6, 4 |
| 80 | 6 | 5 | 3, 43, 55, 59 | 7, 11, 23, 51, 47, 63 | 79, 39, 27, 19 |

For example, the distances from home 7 to the four marks on the larger screen are 3, 4, 8 and 7. It selects just the first two. Every row on that screen still works with $l=4$.

## An exact size for a linear reader

If the four author vectors lie in an affine plane, some nonzero linear combination vanishes with coefficients summing to zero. Split the positive and negative coefficients and normalize each side. The two disjoint groups have the same weighted mean. No linear threshold can keep every member of one group and reject every member of the other. The table demands precisely that comparison. This lower bound needs only the observed membership patterns. It applies even with receiver-specific offsets. Arbitrary nonlinear decoding is outside the claim.

For the converse, use the four specified marks as a convention for orienting the chart. Assign them the triples $(x,y,xy)$ for $(x,y)=(1,1),(1,-1),(-1,1),(-1,-1)$. Put the negative triples at the unique farthest homes in the decoded contacts and zero elsewhere. Simultaneously replace each triple by itself plus its three neighbours' triples, 25 times. Normalize the resulting nonzero vectors to unit length.

A receiver takes its dot product with each author's vector. Include the author when the product reaches the cut for that lag. The first successful cut gives the exact arrival. The cuts below are in units of $1/200$, starting at lag zero.

| Homes | Cuts |
| --- | --- |
| 20 | 196, 100, 1, −100, −196, −200 |
| 80 | 196, 180, 154, 108, 60, 1, −60, −108, −154, −180, −196, −200 |

The test checks all 400 and 6,400 ordered pairs. For integer triples with dot product $a$ and product of squared norms $b$, compare $a|a|q^2$ to $p|p|b$ for a cut $p/q$. This avoids rounding even on the final antipodal cut. The marks, number of additions and cuts are choices of representation on these two charts. They enter neither the repair nor a measurement of speed. The result compresses an order already determined by the contacts. It gives no independent prediction of the law's field amplitudes.

## What changes if we interpret the order as spacetime?

**Hypothesis.** A single ordinary Minkowski chart realizes all indicated dependencies as future causal comparisons. Missing comparisons between the marked events and the indicated earlier or later events are spacelike. This second requirement is strong. A relay protocol can ignore an available signal. The claim allows moving receivers, arbitrary offsets, unequal time gaps and null links.

Use signature $(-,+,\ldots,+)$. Suppose a nonzero combination of the four events with coefficients summing to zero is zero or nonspacelike. Split it as before, reversing the sign if needed. Let the two groups have weighted means $a,b$ with $\delta=a-b$ future causal or zero. Pick the later event $u$ selecting just the first group and the earlier event $v$ selecting just the second. Convexity of the future cone puts $u-a$ and $b-v$ in the cone. So is $u-v=(u-a)+\delta+(b-v)$.

For an event $z$ let $F(z)$ be the mean squared Minkowski interval to the first group minus that to the second, with those same weights. The required comparisons give $F(u)<0<F(v)$. Expanding the squares cancels the terms independent of $z$ and gives

$$
F(u)-F(v)=-2\langle \delta,u-v\rangle\ge0.
$$

This contradiction excludes even a null combination. Hence the four events are affinely independent and their affine span is spacelike. In a suitable inertial frame they form a simultaneous tetrahedron. That frame belongs to the proposed description. No observer has synchronized a clock by this argument.

### A signal test when only deliveries are trusted

In two flat spatial dimensions a realization keeping the positive comparisons must allow an extra causal link. It must allow at least one in the forward direction. If a later witness could instead signal back to an excluded mark, an included mark could signal to that mark, then to its later singleton witness. That last comparison from the included mark is a forward shortcut. The same argument applies to a reversed link at an earlier witness.

On 80 homes the [test](test_dimension.py) partitions all 80 middle events into twenty disjoint quartets. For each of their fourteen subsets it finds a witness at opposite lags $1\le l\le5$. Every excluded home needs at least $l+4$ contacts to reach that witness. Thus an ordinary 2+1 Minkowski account permits **at least twenty distinct forward comparisons at lags four or more below the minimum number of contact steps**. Some corresponding protocol deliveries would fall beyond the recorded books. Each uses a different quartet's middle event. This is a prediction about available routes conditional on the description. Testing it requires an independent way to launch and detect signals outside the collection procedure.

Four is the largest uniform lead in this test with one common middle layer and opposite lags up to five. For each possible pair of marks, the test lists the pairs a ball could exclude with five positions to spare while including the first pair. It suffices to use the smallest possible radius at each centre. No four homes pass all six ordered choices of the included pair.

## Two exact descriptions of the three layers

Keep **every** home at $m-l,m,m+l$ with the table's original $l$. The same unit vectors give both constructions below. For distance at most $l$ their dot product exceeds $1/200$, and beyond it the product is negative. At distances 1 through $2l$ its magnitude is less than $24/25$. At $2l+1$ it is exactly $-1$. The tests verify these bounds and every comparison on the 60 and 240 events.

* **Flat 3+1.** Put all homes at unit radius on the two outer layers and at radius $1/200$ on the middle layer. Give consecutive layers a time separation with square $99999/100000$ in units with signal speed one. The Euclidean chord test requires dot product at least $7/2000$ across one gap and $-49999/50000$ across two. Thus three flat spatial directions also suffice on these layers.
* **Round 2+1.** Keep all homes fixed at their unit vectors on a round two-sphere. Give consecutive layers the time separation $\arccos(1/200)$. The shortest great-circle route gives cuts $1/200$ and $-19999/20000$ across one and two gaps. The same comparisons follow.

Neither construction asserts a fit to the intervening layers. The [chamber construction](CAUSAL.md#a-curved-31-realization) already permits curved surfaces for the full order. A three-coordinate description of the deliveries is compatible with a two-dimensional spatial metric. Interpreting it as physical depth still requires independent ranges, clock comparisons and tests of which signals can propagate.

## Can arbitrary motion preserve the full order in a flat frame?

A [test using only the neighbour deliveries](fields/transit/SIMULTANEOUS.md)
allows arbitrary positions at each collection, in any spatial dimension.
If collection numbers correspond to common times in a Minkowski frame,
at least fourteen forward comparisons outside the recorded reach become
possible on 80 homes. The records alone do not require common times.

## Can the same directions give a radius at every collection?

**The simple radial interpretation fails on the 80-home chart.** Let each home retain its assigned unit direction $u_h$. Allow an arbitrary time $t_j$ and positive radius $R_j$ for each collection label $j$, common to the homes. Place each event at $(t_j,R_j u_h)$ in Minkowski space. Expansion, contraction and changes of rate are all allowed. The positive same-home links give future causal radial increments.

For a pair of labels $i<j$ define

$$
L_{ij}=\frac{\sqrt{(t_j-t_i)^2-(R_j-R_i)^2}}{\sqrt{R_iR_j}}.
$$

A signal between two assigned rays can go from $i$ to $j$ exactly when the chord between their unit vectors is at most $L_{ij}$. The [integer test](test_dimension.py) gives two bounds.

* Homes 20 and 23 are neighbours with dot product below $93/100$. They require $L_{j,j+1}^2>14/100$.
* Homes 2 and 20 are three contacts apart with dot product above $187/250$. Preserving the missing link at lag two requires $L_{j-1,j+1}^2<504/1000$.

The unnormalized numerator is the proper length of a future causal displacement in the time and radius plane. It is at least the sum of the two consecutive lengths. This follows by writing each length as the geometric mean of the two nonnegative increments of $t+R$ and $t-R$ and applying Cauchy–Schwarz. With $a_j=1/\sqrt{R_j}$ the two bounds therefore imply

$$
a_{j-1}+a_{j+1}<\sqrt{18/5}\,a_j.
$$

Use labels zero through ten. Multiply by $\sin(\pi j/10)$ and sum over $j=1,\ldots,9$. The left side is at least $2\cos(\pi/10)$ times the weighted sum of the $a_j$, with positive endpoint terms. This contradicts $4\cos^2(\pi/10)=(5+\sqrt5)/2>18/5$.

Thus a model using these directions, one radius per collection and all positive dependencies must permit an extra route between 2 and 20 at lag two somewhere in this window. This test constrains this particular conversion from the linear reader to spatial bearings. The book has no independent bearing or radius measurement. Other directions, individual trajectories and curved geometries remain open.

### How many extra pairs can signal at one fixed radius?

On home 79's chart, **90 unordered pairs** three contacts apart must be able to signal across any two consecutive collection intervals. The minimum on home 19's chart is **zero**. Count a pair once regardless of which home sends. Its contact distance is the first arrival lag read from the version-four seal using the published cuts above.

Suppose the homes keep their chart directions at one common, constant distance from a centre in Euclidean, round spherical or hyperbolic space. All homes share one time per collection. Each interval can have its own duration, and each must allow every contact to signal. Following contacts therefore preserves every positive collection dependency, with any spare intervals spent waiting. A signal can take any shortest spatial path at unit speed. These are assumptions about possible signals in a static geometry.

Let $\alpha$ be the largest angle between the directions of two homes in contact. For two homes separated by an angle $\theta\le 2\alpha$, take a direction halfway along the shorter angular arc and put an auxiliary point there at the common radius. Each half subtends at most $\alpha$. At fixed radius $R$, shortest distance $D(\theta)$ increases with angle, allowing equality. In flat space the chord is $2R\sin(\theta/2)$. On a sphere of curvature radius $s$ with $0<R<\pi s$, the cosine law gives $\sin(D/(2s))=\sin(R/s)\sin(\theta/2)$ with $0\le D\le\pi s$. In hyperbolic space it gives $\sinh(D/(2s))=\sinh(R/s)\sin(\theta/2)$. Thus each half costs at most $D(\alpha)$, which fits in either interval. The triangle inequality bounds the direct route by their sum. The auxiliary point needs no home or relay.

This angle bound is sharp across the stated class. In the unit round three-sphere put the homes at $(0,u_h)$ on the equator, at radius $\pi/2$ from the pole $(1,0,0,0)$. Their shortest distance is precisely their angle. Giving every interval duration $\alpha$ fits every contact and allows exactly the pairs with $\theta\le 2\alpha$ across two intervals, including equality.

| Chart | Unordered pairs three contacts apart | Of these, able to signal in the equator example | Extra pairs at greater contact distance in that example |
| --- | ---: | ---: | ---: |
| 20 homes | 60 | 0 | 0 |
| 80 homes | 330 | 90 | 0 |

The [exact checks](test_dimension.py) verify that every contact cosine is positive. Its squared value is the rational number $a^2/b$ from the integer triples. If $m$ is the smallest such square, $2\alpha<\pi$ and a pair qualifies exactly when its signed cosine reaches $2m-1$. Every pair on both charts lies strictly to one side of the cut. The qualifying pairs include homes 2 and 20 on every two-interval window of the larger chart.

A separate retrospective count on that chart brackets the cut without taking a minimum. Every contact cosine exceeds $929/1000$, and the cosine for contact $(20,23)$ is below $93/100$. Doubling the squares and subtracting one places the cut strictly between $0.72$ and $0.74$. Of the pairs more than two contacts apart, 90 have cosine above $0.74$ and the other 2,710 have cosine below $0.72$.

These counts concern available signals in the specified descriptions of the two books. Measuring a shortcut would require a signal outside the collection procedure and clocks for its departure and arrival. The bound of 90 assumes fixed directions, constant radius and unrestricted paths. Changing the directions, varying the radius or restricting the paths requires a separate count. The physical spatial dimension remains open.

## Replay

~~~sh
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus/test_dimension.py
~~~
