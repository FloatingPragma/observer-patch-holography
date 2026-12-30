# Bounds for a moving stock and its trail

Use the [complete chart](../../README.md) and a fixed meter $w$. Its full-turn equation at every worker is $3w_u=\sum_{u\to v}w_v$ modulo nine. Collector terms are zero. A full turn therefore changes no door contribution. With one new grant and one resident per worker, every paid prefix up to absorption is a walk $x_0,\ldots,x_m$ with one surplus. Its stock and the door terms over all payers telescope to $w_{x_0}$. Call this value $Q$. Measure the largest displacement from $x_0$ before the radius-$r$ sum first differs from $Q$.

## Shortest paths and detours

Along a geodesic, the last $r$ payers are precisely the previous path vertices inside the moving ball, or take all of them if fewer. The sum at step $k$ is therefore
$$
w_{x_k}+\sum_{j=\max(0,k-r)}^{k-1}(w_{x_j}-w_{x_{j+1}})=w_{x_{\max(0,k-r)}}.
$$
Thus $x_0$ through $x_{m-r}$ must belong to one connected constant-$Q$ component if $m>r$. Let $L$ be the maximum intrinsic diameter of those components, computed by shortest paths restricted to the component. The geodesic has $m\le r+L$. On this chart every meter has $L=4$ for either 3 or 6 and $L\le5$ for every nonzero digit. At radius zero every successful path, even if it doubles back, stays in the same component. The [reader](read.py) checks the full-turn equations and component diameters directly.

There is also a bound for any radius $r\ge1$. Stop at the first arrival at displacement $D$, with $b$ inward steps by then, where a step is inward if its distance from the launch decreases. Working contacts change lane on a bipartite chart, so the distance changes by exactly one. Let $T_j$ denote the first step reaching distance $j$. Mark a level $j$ from 0 through $D-r$ good when $T_{j+r}=T_j+r$. Every payer before $T_j$ is then outside the ball at $T_{j+r}$ by the distance difference. All $r$ intervening payers are inside. Telescoping forces $w_{x_{T_j}}=Q$. Consecutive good levels have consecutive first arrivals. Their vertices form a geodesic of weight $Q$.

At most $b$ first-passage gaps $T_{i+1}-T_i$ exceed one. Each spoils a consecutive interval of at most $r$ levels. The remaining good levels form at most $b+1$ runs, each with at most $L+1$ vertices. Thus $D-r+1\le br+(b+1)(L+1)$, or
$$
D+1\le (b+1)(r+L+1).
$$
For $D<r$ the result is immediate. It is necessary, with tighter finite limits below.

## Exhaustion of the first two radii

Start separately at every working register with $Q=3$ or 6. The [search](bounds.py) branches on the three possible first issues at each newly visited worker. On revisiting a worker its next issue is forced by the last one. Reaching a physical collector ends the branch. The working surplus is unique, so apart from idle service this covers every choice of initial doors. Each explored choice need not occur after the settled preparation. Enlarging the allowed openings gives a valid upper bound.

To test the proposed next step $u\to v$ use the trail just **before** it. The changing payer lies inside the new ball. The new deposit $w_v$ plus the increment $w_u-w_v$ exactly equals $w_u$. Add that to the old terms inside the ball about $v$. A branch that fails the equality cannot qualify for a longer successful prefix. Also keep a flag for whether every omitted term was individually zero at every step. After checking the equality, apply the actual change, descend, and undo it on return. The search terminates by exhaustion with no length cutoff. Distances use the full working chart.

In the reference meter the even and odd weights are $(t,-t)$, in the second $(t,2t)$, and in the third $(t,5t)$. Multiplication by 1, 4 or 7 gives the nine possibilities. Those multipliers fix both 3 and 6. The third is twice the second minus the reference, so a correct reading for the first two works for all. The third is also five times the second with lanes interchanged. This lane swap preserves the ordered working graph and swaps 3 with 6 after multiplication. Hence the second and third have identical extrema over these launches.

| Radius | Meters required | Each omitted term zero | Successful path prefixes, including launches | Most working payments | Greatest displacement |
|---|---|---|---:|---:|---:|
| 1 | Any fixed one or all | Either test | 110,484 | 21 | 5 |
| 2 | Reference | No requirement | 925,928 | 32 | 8 |
| 2 | Second or third | No requirement | 908,436 | 34 | 8 |
| 2 | All | No requirement | 814,784 | 30 | 7 |
| 2 | Reference | Required | 620,264 | 25 | 6 |
| 2 | Second or third | Required | 618,670 | 25 | 6 |
| 2 | All | Required | 606,314 | 25 | 6 |

These are counts of routes through successful working receipts, without multiplying in unvisited hand choices. The two maxima in a row can occur on different paths. The [native controls](README.md) attain the displacement bounds. The payment maxima above are for the enlarged choice of initial doors alone.
