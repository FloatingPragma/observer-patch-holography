# Independent check of the ten-owner comparison

**The layer bound holds in the stated sharp detector model. A stronger result holds on graphs with at most three neighbours per owner.** At the registered colour coupling, let $V$ be the work in electric variance across the intact joint comparison, in units where the weak charge is one. If $V<759/648$, all ten occupied addresses must form a connected set by themselves. The [measured value](readings.json) is $750/648$, leaving a margin of $1/72$. This bounds the diameter by nine hops. A separated example on the very same graph attains equality at $759/648$.

There are two important qualifications. The tenth owner is the probe. If the probe has at most one occupied neighbour, as it does on the measured host, the nine are connected too. Otherwise the probe can join disconnected groups. Also $V$ is only part of the total work. An explicit separated comparison below has lower total work than the host. The result gives a threshold for preserving a specified joint reading at fixed variance. It leaves the free lifetime and subthreshold binding questions of [OW-13](../../solutions/row_13.md) open.

## Replay and hypotheses

I reran the [production check](measure.py) and independently read the Level 1 enrolment from `neighbors.u32` and `electric.i8`, verifying the manifest, file and sphere digests against the [receipt](readings.json). I expanded the colour terms as six permutations of the three missing colours and six permutations of each triple, with sign the product of the permutation signs. In each triple start with the weak letter followed by the two colours in cyclic order after the missing one. Multiply by the weak coefficients $(2,-1,-1)$ for each of the two probe sectors. The strict outputs are the two signed pairs. Adding the returned B–C exchange to the two-pair vector gives these coefficients up to a common factor. The even acceptance is $3/4$ and each local projector accepts with probability $1/3$.

For each final word I reconstructed the field change independently by removing each tree edge and summing the stock changes on its first endpoint's side. The returned-path rule makes this exact. Interior endpoints have their original stocks and on a tree no extra circulation is possible. For the initial gradient I solved the graph Laplacian with owner 0 as reference. This reproduced all 162 field classes, the field SHA-256 `249414948bd6a52ca77931c386d444e26536f48f49b2d8e9496fd357d9284aa7`, every edge variance and the exact total. All 1,008 split and 14 whole cuts checked. The same permutation calculation reproduced all 45 initial, copied and sharp one-step odd probabilities. I used the bridge criterion for the last comparison. A unit simple path has zero overlap with every cycle precisely when it uses only bridges, and the [calendar check](../../row_13/weak_partner_binding/measure.py) verifies that the face curls span the cycle space. Only 0 and 16 still return certainly odd after that step.

At each of the 27 weak positions the three route sums cancel coefficient by coefficient. The source squared norm at that placement is 576 per collar. The recombined squared norms with neither, probe or route information copied are 0, 1,152 and 1,728 before dividing by $9\cdot576$. With the probe read early there is no such cancellation. The [layer proof](README.md#a-cost-on-every-separating-layer) correctly requires the two probe values in the same comparison. The split case uses two out of three unordered pairs of placements crossing the boundary. The whole case uses integer differences of the electric record on each seam. The resulting $D/36$ and $11D/144$ inequalities are valid. This argument uses the specified path translations on the *same* preparations and exact agreement, including all unobserved output records.

## Stronger estimate from the same comparisons

Fix a reference weak position in each group $g$ and choose fixed unrecorded paths. Give each path the sign for a positive entry at its first endpoint. On any edge write $R_g$ for the signed integer count from the reference to the probe, and $K_{gj}$ for the count from position $j$ in that group to the reference. Thus one of the three $K_{gj}$ is zero. Write $\ell_g$ for the weak charge, 0 or $-1$, and $J_g$ for its position.

For a fixed final weak assignment at the dark port, the three incoming vectors have lengths proportional to $2,1,1$. Equality in the triangle inequality aligns all three after the return translations. The six initial assignments are connected by sharing these outputs. Consequently their conditional mean electric readings at the reference positions differ by exactly the differences of $\sum_g R_g\ell_g$. This expression has the required changes under each unit exchange and the connected comparison leaves only a common additive offset. The other records can be retained in the vectors. Each certainly odd exchange also matches its two alternatives after translation. Moving the weak letter within its group changes the reading by $(\ell_g-c)K_{gJ_g}$. The other two letters have the same charge $c$.

Thus, up to a common constant on the edge, the conditional mean is

$$
\sum_g R_g\ell_g+\sum_g(\ell_g-c)K_{gJ_g}.
$$

The positions are independent and uniform conditional on the weak assignment, by the measured 27 equal probabilities and identical six weights at each. Work in their conditional means gives a lower bound on the full variance work. Put $U_g=3R_g+\sum_jK_{gj}$, $S=\sum_gU_g$ and $H(U)=\sum_g w_g(2U_g-S)^2$ with $w=(4,1,1)$. At $c=1/3$, conditioning first on the weak assignment gives the following lower bound per edge.

$$
V_e\ \ge\
\frac{17}{36}\sum_g\operatorname{Var}_{j}(K_{gj})+\frac{H(U)}{432}.
$$

The first coefficient is half the average of $c^2$ and $(1+c)^2$. The second term is half the variance of $\sum_g U_g\ell_g/3$ over the six assignments with weights $w_g/12$ per probe sector.

Count an edge if some $R$ or $K$ is nonzero. Let $m$ be the number of groups with nonconstant $K$ there. In units of $1/648$ the edge costs at least **$54+23m$**.

* For $m=0$ use $U=3R$ and [the integer inequality](../../row_13/weak_partner_binding/Bound.lean). This gives 54 and at least 81 when $\sum R_g$ is odd.
* For nonconstant integer triples, the minimum variance is $2/9$, attained at two equal entries and a third differing by one. The next variance is at least $2/3$, by the three pairwise squares. Thus each active group contributes at least 68. This suffices for $m\ge2$.
* At $m=1$ with that minimum variance, exactly one $U_g$ is nonzero modulo three. Each $2U_g-S$ is then nonzero modulo three. Hence $H(U)\ge6$, adding at least 9 to the 68.

The union of the counted edges connects all ten addresses since the integer currents have their prescribed endpoint divergences. Put $L$ equal to its edge count and $t$ equal to the sum of $m$ over it. Each triple needs at least two edges to connect its positions, so $t\ge6$. We have $648V\ge54L+23t$. The edge estimate also sharpens the deployed layer bound to $V\ge D/12$.

Suppose $648V<759$. Then $L\le11$. At $L=11$ only $t=6$ or $7$ can fit. In either case at least one triple is a separate component of the local $K$ paths, away from the probe. Indeed two triples have only their own two edges and the remaining triple has at most three edges, allowing at most one additional vertex. The boundary of that separate component has $m=0$ throughout. Its net $R$ current is one. An odd boundary edge adds at least 27, giving $54\cdot11+23\cdot6+27=759$, a contradiction.

Thus $L\le10$. If the ten marked sites need any outside owner to connect, the counted graph must be a tree with one additional owner. Root it at the probe. Removing each edge fixes its conditional mean current by the charges in the detached subtree. A subtree containing only the additional owner has no such current and cannot be a counted branch. With degree at most three, each branch has at most two children. The next finite calculation minimizes over every such tree without fixing any distances or the shape of a triple.

## Exact tree minimum

Use the counts of A, B, C positions and unmarked relays in a subtree. If it contains $t$ sites of a given triple, its charge contribution in raw thirds is $t+dI$, where $d=3\ell-1$ and $I$ indicates that the weak position is among those $t$. At fixed weak assignment, $\Pr(I=1)=t/3$ independently for each group. The program computes the edge variance in units of $1/648$ and adds it to the least cost over the possible root types and two child count vectors. The probe itself allows three children. Empty branches cost zero. The outputs are **705** without a relay and **759** with one. This proves the stated threshold.

~~~python
from functools import cache
from itertools import product

@cache
def price(u):
    a = b = 0
    for s, i in product(range(2), range(3)):
        w = (4, 1, 1)[i]
        m = v = 0
        for j, t in enumerate(u[:3]):
            d = -1 - 3 * (s if j == i else 1 - s)
            m += (3 + d) * t
            v += t * (3 - t) * d * d
        a += w * m
        b += w * (m*m + v)
    cost, rem = divmod(12*b - a*a, 36)
    assert rem == 0
    return cost

def splits(u):
    for x in product(*(range(k+1) for k in u)):
        yield x, tuple(t-k for t, k in zip(u, x))

@cache
def branch(u):
    if not any(u):
        return 0
    if not any(u[:3]):
        return float("inf")
    return price(u) + min(
        branch(l) + branch(r)
        for j, t in enumerate(u) if t
        for l, r in splits(tuple(x-(j==k) for k, x in enumerate(u)))
    )

for relay in (0, 1):
    print(min(branch(a) + branch(b) + branch(c)
              for a, rest in splits((3, 3, 3, relay))
              for b, c in splits(rest)))
~~~

## Two controls against overreading the threshold

Both use the same enrolled graph, both strict writes, the same signed projections and all returned comparisons. These are additional constructed geometries. The triples and the probe below are given in A, B, C, P order. The initial doubles are at A and C. Every listed connection lies on the enrolled graph. The checks use the same subtree charge differences and signed permutation method described above.

* **The probe can connect the nine.** Take (0,3,16), (4,7,8), (25,27,66), 1. Join each centre to its two tips and add 0–4, 3–1 and 1–25. Removing 1 disconnects the six from the three. This relaxes the host restriction on probe neighbours. The variance is $714/648$ and the commissioned gradient preparation gives total work 1.225417612080, below the host's 1.300879649874.
* **The variance bound is tight.** Take (48,44,40), (51,49,50), (54,57,72), 55. Use the chain 40–44–48–52–55–54, adding 48–51, 51–49, 51–50, 54–57 and 54–72. The first triple now uses returned comparisons through 44. Owner 52 is a vacant relay. Dropping it disconnects the occupied graph. The variance is $759/648$. The initial gradient gives total work 1.368795184386. An alternative common cycle offset can lower the total while preserving all relative shifts. Solve for the gradient with mean charges $1/18$ on the nine sites and $-1/2$ at 55. Subtract the previous mean field from this gradient and add that divergence-free difference to every initial field. The new mean work is $149990423157122403973/2226945341497156389522$, giving **1.238648835383** total. Even the original host optimized by the same prescription gives 1.269052753553. These are admissible field preparations for the static comparison. The calculation makes no claim that an autonomous release performs the redressing.

A work bound that applies only while this full comparison passes cannot establish its persistence. A test of autonomous stability would need the same identifiable released groups and an independently justified energy comparison with all accessible fragments.
