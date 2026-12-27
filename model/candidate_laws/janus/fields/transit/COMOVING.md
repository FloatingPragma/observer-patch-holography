# Can separate local clocks rescue an expanding chart?

**Janus v1 · 2b.** Pick the home farthest from each sender in the [recovered contacts](README.md). On 80 homes the seals first reach those partners at collection 11. Suppose the homes follow the expansion of a flat, round or hyperbolic space. A signal to at least one of those partners could arrive by collection **6** in flat space and by **9** in either of the other two. This holds for arbitrary assignments of increasing times to each home's events.

This prediction tests a particular reading of absence. If independent signals can travel where the copy rule has yet to deliver, the two readings can differ. The journals alone do not measure the earliest possible arrival. The final law remains open.

[Exact checks](comoving.py) · [Path controls](test_comoving.py) · [Free motion with simultaneous collections](SIMULTANEOUS.md) · [Time before a merge](CLOCK.md)

## A comparison a listener could make

Start each message at its author's seal. At the receiver ask whether the message could reach it by its own collection $m$. Count the seal as zero there too. Home clocks need no common origin, interval or gain. We ask only about the collections, excluding the three earlier answers.

Take a candidate geometry with unrestricted signals at unit speed in the metric $-d\eta^2+g$. Multiplying this metric by any positive factor leaves the same signal cones. This includes any common expansion history with a positive scale factor $a(t)$, by writing $d\eta=dt/a(t)$. In this comparison homes stay at fixed positions in $g$. They may be in any spatial dimension. Use ordinary Euclidean space, a full round sphere or simply connected hyperbolic space. No quotient or obstacle enters. The test asks if such an account **exists**. It assigns no conformal time to a journal.

Require only that every neighbour delivery can get through from collection $k$ at the sender to $k+1$ at the receiver. The following entries bound the first available signal to **some** farthest partner, allowing either direction. They hold again in any window of that many steps. The flat and round bounds are sharp for these positive requirements. The hyperbolic bounds suffice for exclusion.

| Homes | Recorded | Flat | Round | Hyperbolic |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 5 | 3 | 5 | at most 4 |
| 80 | 11 | 6 | 9 | at most 9 |

## Four transmissions cancel the clocks

Write $i^*$ for the unique farthest partner of $i$. This pairing takes neighbours to neighbours, as [checked](incidence.py) on both recovered charts. Write $d_{ij}$ for the proposed spatial distance and $F_i=d_{i i^*}$. For an edge $ij$ put

$$
 Q_{ij}=\frac{F_i+F_j}{d_{ij}+d_{i^*j^*}} .
$$

Omit zero denominators. If two partners coincide, one of the opposite transmissions already fits by monotonicity of the home times.

Suppose **every** signal to a farthest partner misses collection $m$. Write $A_i$ for the proposed time from zero through $m$ at home $i$. Adding the two missing directions between partners gives $A_i+A_{i^*}<2F_i$. Send two walks starting at $i,j$, alternating across their edge for $m$ steps. They finish at the two homes in some order. Adding the positive inequalities cancels the starting offsets and gives $2m d_{ij}\le A_i+A_j$. Add the walks on the opposite edge. Thus

$$
 m < \min_{ij} Q_{ij}.
$$

No argument about simultaneous events enters this step.

## A sharp edge test in flat and round space

Let $R$ be the [maximum possible minimum radius](RANGES.md#a-bound-shared-by-all-drawings) for vectors with opposite partners and all edges at most one. On the two charts $R$ is about $1.40126$ and $2.86472$. Thus for **any** unit vectors $v_i$ with $v_{i^*}=-v_i$, some neighbouring pair makes an angle $\beta$ at least $\theta=2\arcsin(1/(2R))$. Otherwise scaling up until an edge has length one would beat the radius bound.

In flat space take $v_i$ along the displacement from $i^*$ to $i$. Project onto the unit vector along $v_i-v_j$ for that edge. The two farthest displacements have projections $F_i\sin(\beta/2)$ and $-F_j\sin(\beta/2)$. Their difference is bounded by the sum of the two edge lengths. Hence $\min Q_{ij}\le 2R$.

On a unit sphere take the same directions in the surrounding Euclidean space. Use latitude along the same projection axis. Latitude changes by at most the length of a spherical path, by the triangle inequality for distance to the pole. The projected chord from $i^*$ to $i$ has length $2\sin(F_i/2)\sin(\beta/2)$. An interval of that length has the smallest change under arcsine when centred at zero, since the derivative increases with absolute argument. The latitude difference is therefore at least

$$
 2\arcsin(\sin(F_i/2)\sin(\beta/2))\ \ge\ F_i\beta/\pi .
$$

The second inequality follows from concavity of $\arcsin(c\sin x)$ on $[0,\pi/2]$ for $0\le c\le1$, using the chord between its endpoints. The opposite sign holds at $j$. Subtract the two latitude changes and use the lengths of the two edges. Hence $\min Q_{ij}\le\pi/\theta$.

The [optimal positions](embedding.py) have radius $R$, edge length one and exactly opposite partners. They attain both bounds, using their unit directions on the round sphere. With a time step of one edge every required link fits and no farthest partner can be reached before the stated cut. The [integer and rational checks](comoving.py) locate the first multiple of $\theta$ past $\pi$ using the sign of $\sin(m\theta)/\sin\theta$.

**Positive control.** The round construction on 20 homes reproduces the *entire* collection order. The cosines at contact distances one through five are $\sqrt5/3,1/3,-1/3,-\sqrt5/3,-1$. Each angle exceeds the preceding multiple of $\theta$. The walk along the edges gives the upper bound. On 80 homes this particular placement already admits 360 extra ordered pairs at lag four. The universal farthest-pair bound allows the placement to change.

## A check for negative curvature

Let $o$ minimize the sum of squared distances to the homes in hyperbolic space. A minimum exists since the sum diverges at infinity. Represent the homes by tangent vectors $y_i$ at $o$ whose directions and lengths are their bearings and distances. Their sum vanishes by the first variation. In unit curvature radius the polar metric has angular coefficient $\sinh^2 r\ge r^2$, so passing to tangent vectors can only shorten paths. The [neighbour average](simultaneous.py) contracts centred inputs by at most $\rho$, with certified upper bounds $1493/2000$ and $1879/2000$. Thus for unordered edges

$$
 \sum_{ij}d_{ij}^2\ \ge\
 3(1-\rho)\sum_i\|y_i\|^2\ \ge\
 \frac{3(1-\rho)}4\sum_i F_i^2 .
$$

The last step uses the path by way of $o$. If all ratios exceed $K$, adding the squares of the two edge lengths in each opposite pair and bounding by their squared sum gives

$$
 2K^2\sum_{ij}d_{ij}^2 < \sum_{ij}(F_i+F_j)^2 \le 6\sum_i F_i^2 .
$$

Consequently $\min Q_{ij}\le2/\sqrt{1-\rho}$. The tangent argument also checks the flat exclusion independently with looser deadlines.

## What changes if the homes move?

Let each home travel a spatial path of length at most $\nu A_i$, with $0\le\nu<1$. Use as its representative the point halfway along that path by length. Every recorded position lies within $\nu A_i/2$ of it. For the representative distances the two alternating walks now give $2m d_{ij}\le(1+m\nu)(A_i+A_j)$. Missing both transmissions requires $2F_i>(1-\nu)(A_i+A_{i^*})$. Thus for the relevant upper bound $K$ on the minimum ratio,

$$
 \frac{m(1-\nu)}{1+m\nu}<K,\qquad
 \nu>\frac{m-K}{m(1+K)} .
$$

On 80 homes at lag ten, at least one home would need an average speed above 6.34 percent of signal speed on the flat chart or above 1.05 percent on the round chart. These are necessary conditions if every missing route is forbidden. Motion obeying them has yet to be constructed. A receiver that waits to merge several messages can also miss a faster signal. The records give no measurement of either speed.

~~~sh
python -B -m model.candidate_laws.janus.fields.transit.comoving
~~~
