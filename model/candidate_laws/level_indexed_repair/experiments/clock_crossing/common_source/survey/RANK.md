# Can nonlinear clocks turn these returns into direct ranges?

**Level-indexed repair v0.1 · 2a and 2b · Complete Level 0.** The final law remains open. On a new compensated purchase, all 588 registered returns gave the forecast group gap and issue gap. Even if every sender chooses its own strictly increasing conversion of the group gap, the exact readings cannot be shortest distances in a flat space, a round sphere or hyperbolic space of at most three dimensions with a fixed delay per relay. If several distances can fall in one bin, **one three-dimensional Euclidean model fits the same table**.

[Plan and table](RANK_PLAN.md) · [Native experiment](rulers.py) · [Records](rulers.json.xz) · [Independent check and integer coordinates](rank.py)

## What the readers measured

The earlier [eight readers](GEOMETRY.md) and [ten readers](RING.md) leave a common alternative. Convert a group gap $D$ into $\sqrt D$. Give the first reader on the ten-cycle eight zero bits. At each step flip the next of the first five bits cyclically. The squared Euclidean separation is the shorter arc. From 6 extend the path through 9, 4 and 17 by setting a fresh bit on each step. This fits both earlier tables exactly in eight dimensions. The dimension belongs to a mathematical fit. It gives no count of physical directions.

For seed 63456, placement 1, use stock four, both intake priorities and both work orders. The 49 pairs each run on a separate replica with the same payment words. Each station number $u$ names home $\lfloor u/2\rfloor$, lane $u\bmod 2$. At clearance buy $3+8(3-r_u)$ units at each worker with $r_u$ working contacts. The earlier [survey](README.md) provided those counts. The controller supplies the opening cut. There is no calibration purchase on this opening.

At each sender use local receipt $jr_u$, for $j=1,2,3$ since the cut. In the partner's delivered column find the first receipt reporting that mark or later. Back at the sender find the first report of that receipt or later. Subtract the group numbers at the two endpoints. A group is a maximal run of receipts. Count the issues between the same endpoints independently. Repeat in reverse. No coordinate or service count enters either subtraction.

| Per priority, out of 294 | Group gap $D$ | Issue gap $3D$ | Both | Missing |
|---|---:|---:|---:|---:|
| Stock-four opening | 274 | 227 | 227 | 0 |
| Compensated purchase | 294 | 294 | 294 | 0 |

All 38,766 delivered column entries including the opening agree with a separate traversal of the matched tickets. These are deterministic checks of the chosen inputs. The 49 pairs were selected from the earlier contact map. Repetitions on exact replicas do not give independent samples of a population.

## Why the exact ties matter

Take just the forward seven by seven table in the plan. Let $R_{ij}$ be shortest distance from sender $i$ to relay $j$ in one static geometry. Absorb the round-trip factor into the units. Test

$$
 R_{ij}=F_i(D_{ij})-b_j,\qquad B_{ij}=F_i(3)-b_j.
$$

Each $F_i$ can be any strictly increasing function, including a sender delay. Even a signed additive $b_j$ is allowed. The same group gap at a given sender must have the same conversion. This assumption excludes conversions that depend on the starting event, path or direction.

Use $\phi(t)=t^2$ in flat space, $\cos t$ on a round sphere and $\cosh t$ in hyperbolic space. In the last two cases use the curvature radius as unit. Consider the matrix $Z_{ij}=\phi(R_{ij})-\phi(B_{ij})$. Every entry above its diagonal vanishes. For each diagonal pair $(i,j)$ the following other sender $u$ and relay $v$ give $D_{iv}=3$ and reverse the comparison, so $(D_{uj}-D_{uv})(D_{ij}-3)<0$.

| $(i,j)$ | (2,1) | (4,5) | (6,19) | (22,33) | (0,11) | (34,25) | (8,15) |
|---|---|---|---|---|---|---|---|
| $(u,v)$ | (0,5) | (6,19) | (4,5) | (34,1) | (8,25) | (6,19) | (6,19) |

Write $R=R_{ij}$ and $B=B_{ij}=R_{iv}+b_v-b_j$. Let $d(j,v)$ be the separation of the two relays.

* If $D_{ij}=5$, then $B<R$. Also $b_j-b_v<R_{uv}-R_{uj}\le d(j,v)\le R_{iv}+R$. Thus $-R<B<R$.
* If $D_{ij}=1$, then $B>R\ge0$. On a sphere $b_v-b_j<R_{uj}-R_{uv}\le d(j,v)$. The route via the antipode of sender $i$ gives $d(j,v)\le2\pi-R_{iv}-R$, hence $B<2\pi-R$.

These strict bounds prevent every diagonal cancellation, including reflections of the cosine. Thus $Z$ has rank seven.

In flat dimension $d$, expanding the squares leaves a row term, a column term, $d$ coordinate products and one product $2F_i(3)b_j$. This gives rank at most $d+3$. On a round sphere $\cos R$ is an inner product in $d+1$ coordinates. On the unit hyperboloid $\cosh R$ is the corresponding Lorentz product with time positive. Each addition formula for $\phi(B)$ uses two products of a row and a column. Again the rank is at most $d+3$. All three bounds contradict rank seven when $d\le3$.

## What survives finite resolution?

For a flat model with $R\le M$, suppose $|R_{ij}+b_j-F_i(D_{ij})|\le e$. Let $\delta$ be the smallest adjacent step between the three converted values, and $L$ the largest span of those values at any sender. If $3e<\delta$, each diagonal has magnitude at least $m=(\delta-e)(\delta-3e)$. Indeed $|R-B|\ge\delta-e$. For a five the reversed comparison loses at most $2e$ at $u$ and $e$ at $i$, leaving $R+B\ge\delta-3e$. For a one $B\ge R+\delta-e$. Entries above the diagonal are bounded by $U=e(2M+e)$ and all entries by $V=(L+e)(2M+L+e)$. Every nonidentity permutation uses an entry above the diagonal. Thus $m^7>5039UV^6$ suffices for exclusion. The books give no such independent error budget.

Two controls show the limits. A constant conversion permits two coincident clusters at unit separation. More importantly, after looking at the table we fitted fourteen distinct integer points in three dimensions. Read 1 below distance 1,000, 3 between 1,000 and 1,200 and 5 above 1,200. Checking squared lengths with integers gives every entry in both directions, with no point on a threshold. A continuous strictly increasing readout before rounding can also fit. Map the occupied range in each band linearly into the corresponding group value plus or minus one quarter and interpolate in the gaps. The coordinates and bands were chosen using these readings. They have no independent predictive status.

The result constrains the exact group instrument. Moving readers, other geometries, multiple routes and unresolved arrival times remain open. No proper clock, gravity or particle mass has been inferred.

Run `python -B rank.py` here for the archive audit and `python -B rulers.py` with the native service for a byte comparison. The SHA-256 of the decompressed record is `5544988c657b96e7a4993f9ca98eb636d256f9938df777ae67915425446f3c0f`.
