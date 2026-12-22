# Can the first route between stations measure their distance?

**The earliest routes fail as direct light times.** Four of
the five stations violate a Euclidean distance inequality
on every tested cut. Allowing each station its own constant
clock rate and a common expanding or contracting scale still
fails across the four cuts of each history.

[Plan](RANGES_PLAN.md) · [Reader](ranges.py) · [Lag tables, cycles
and determinants](ranges.json) · [Verification and cross-label
tests](audit_ranges.py) · [Controls](test_ranges.py)

## 1 · Records and clocks

Take the [five-station selection](ORDER.md) from L3-818010.
Indices 0 through 4 stand for homes 0, 654, 572, 1204 and
1019 in order. Keep these addresses on four ordinary L3
Shuttle settlements. The earlier selection already used paths
near label 100 on 818010. Receiver 0 reads the shared survey
at its seal. Receiver 1279 checks the same observations.
Each active write counts $\pi/(6\log3)$ on the originating
reference clock. Equal labels alone give no simultaneity.

Carry information through each actual appointment in both
directions in order. Allow one additional path from a
preceding close to every new close sharing a corner. That
path carries only information already present at the preceding
close. This is the contacts and rings convention of the
[order test](ORDER.md). No separate light pulse is observed.

## 2b · Do the earlier and later routes agree?

For distinct stations $i,j$ at label $t$, $F_{ij}$ is the
least positive $f$ with a path from $(i,t)$ to $(j,t+f)$.
$P_{ij}$ is the least positive $p$ with a path from $(i,t-p)$
to $(j,t)$. Both describe travel **from $i$ to $j$**.
Search 21 writes each way. All thresholds occur within 14.

Suppose that signals leave immediately, the first close at
or after arrival registers them, and the observed paths give
the exact thresholds. For fixed travel time and equal clock
increments, the two tests differ only by translating their
endpoints. Thus $F_{ij}=P_{ij}$ even with arbitrary constant
clock offsets. Each $F_{ij}$ must also stay constant over
the four labels.

| L3 start | Unequal pairs out of 20 at 100, 200, 300, 400 | Largest gap in writes | Pairs with changing $F$ |
|---|---|---:|---:|
| 717002 | 4, 4, 7, 6 | 2 | 11 |
| 818010 | 4, 1, 3, 1 | 1 | 5 |
| 919006 | 10, 2, 3, 5 | 1 | 12 |
| 1020040 | 11, 5, 3, 4 | 3 | 12 |

### A distance test that leaves one range out

For symmetric static distances $d_{ij}$ in travel units per
write, adding opposite arrival bounds cancels the offsets.
For $D_{ij}=2d_{ij}$ and $U_{ij}=F_{ij}+F_{ji}$,

$$
U_{ij}-2 < D_{ij}\le U_{ij}.
$$

For each group of four including 0 the matrix with entries
$D_{0i}^2+D_{0j}^2-D_{ij}^2$ on its other three sites is
twice the Euclidean Gram matrix. It depends affinely on the
six squared lengths. Positive definiteness at all 64 vertices
of their closed interval box would force spatial span three
throughout that box. No group passes. For the triples 123
and 234 the vertex determinants have both signs. For 124
and 134 all are negative on all 16 cuts. These extrema at
the vertices alone cannot rule out the entire interior.

A stronger check works in any Euclidean dimension. With
positions $x_i$ in the doubled units,

$$
D_{01}^2+D_{24}^2-
\sum_{i\in\{0,1\},\,j\in\{2,4\}}D_{ij}^2
=-\|x_0+x_1-x_2-x_4\|^2\le0 .
$$

Minimize the left side over the closed box by using $U-2$
on the positive terms and $U$ on the negative terms. All
sixteen lower bounds are **positive**.

| L3 start | 100 | 200 | 300 | 400 |
|---|---:|---:|---:|---:|
| 717002 | 164 | 117 | 124 | 29 |
| 818010 | 140 | 115 | 162 | 84 |
| 919006 | 180 | 244 | 209 | 160 |
| 1020040 | 147 | 331 | 173 | 196 |

For example, on 818010 at 100 the bound is
$23^2+24^2-14^2-15^2-20^2-12^2=140$.
This leaves the pair 34 untouched. The separate midpoint
construction also fails on every cut before it can predict
the withheld distance 34. Neither reflection of the last
two stations supplies a prediction. A control using regular
tetrahedra verifies recovery of both reflections when available.

## 2a · Can different clock rates restore the predictions?

At home $i$ let the time of a close in a hypothetical common
proper time be $T_i(n)=b_i+r_i n$ with arbitrary $b_i$ and
$r_i>0$. Keep comoving positions and a constant positive
optical travel interval $d$ per directed pair. The two
directions can have different intervals. For scale factor
$a>0$ let $\eta$ have derivative $1/a$. A departure at $s$
arrives at $g(s)=\eta^{-1}(\eta(s)+d)$.

If $a$ is nondecreasing, $g$ expands or preserves intervals.
If $a$ is nonincreasing, $g$ contracts or preserves them.
This follows by shifting the integral of $1/a$ over a fixed
duration to a later start. For smooth $a$ the derivative is
$g'(s)=a(g(s))/a(s)$.

For one direction let $(l,h)$ be an unreachable pair of labels
and $(u,q)$ a reachable one. Then $g(T_i(l))>T_j(h)$ and
$g(T_i(u))\le T_j(q)$. Offsets drop out of both comparisons.

* **Nondecreasing scale**, $u>l$. The arrival separation
  is at least $(u-l)r_i$ and less than $(q-h)r_j$.
* **Nonincreasing scale**, $h>q$. The arrival separation
  is greater than $(h-q)r_j$ and at most $(l-u)r_i$.

| Observation | Unreachable | Reachable |
|---|---|---|
| Forward | $(t,t+F-1)$ | $(t,t+F)$ |
| Past | $(t-P+1,t)$ | $(t-P,t)$ |

At one label this gives $r_j>(P-1)r_i/F$ for expansion and
$r_i>(F-1)r_j/P$ for contraction. For a cycle of strict
inequalities $r_b>c\,r_a$, the product of the factors $c$
must be less than one. The [stored test](ranges.json) finds
the shortest contradiction, taking the largest product at
that length. Pair observations within a label first. Combine
the resulting bounds on the rates across labels of the same
history in the last column. A dash means no cycle was found
by that comparison and leaves existence open.

| L3 start | Expansion at 100, 200, 300, 400 | Contraction at 100, 200, 300, 400 | All within-label bounds, expansion and contraction |
|---|---|---|---|
| 717002 | –, –, 1, 1 | 64/63, –, –, – | 1, 64/63 |
| 818010 | –, –, –, – | –, –, –, – | –, – |
| 919006 | –, –, –, – | 1, –, –, – | 1, 1 |
| 1020040 | 1, –, –, – | –, 12/11, –, – | 1, 169/154 |

### Comparing pairs from different labels

The [audit](audit_ranges.py) also pairs each unreachable
observation with every reachable one in the same direction,
allowing different anchor labels. This follow-up uses the
same inequalities. Each history now has a two-link
contradiction for each direction of scale change.

| L3 start | Nondecreasing scale | Nonincreasing scale |
|---|---:|---:|
| 717002 | 1 | 736/637 |
| 818010 | 1 | 66144/66043 |
| 919006 | 300/299 | 31003/31000 |
| 1020040 | 88/87 | 2444/2057 |

For 818010 the following comparisons suffice. Subscripts
on $r$ here refer to the actual home addresses.

| Scale | Sender → receiver | Unreachable | Reachable | Consequence |
|---|---|---|---|---|
| Nondecreasing | 1204 → 1019 | (287, 300) | (300, 313) | $r_{1019}>r_{1204}$ |
| Nondecreasing | 1019 → 1204 | (200, 212) | (300, 312) | $r_{1204}>r_{1019}$ |
| Nonincreasing | 654 → 0 | (400, 412) | (87, 100) | $r_{654}>(312/313)r_0$ |
| Nonincreasing | 0 → 654 | (300, 312) | (89, 100) | $r_0>(212/211)r_{654}$ |

With variable increments replace each rate by its average
on the named interval. Let $K_i$ be the ratio of the largest
to smallest such average at home $i$. For a two-link
product $C$ the two inequalities require $K_iK_j>C$.
On 1020040 under contraction, for instance, one of the
two ratios must exceed $\sqrt{2444/2057}>1.09$. This
is a necessary bound. The [separate clock test](CLOCK.md)
allows arbitrary strictly increasing conversions and uses
additional labels.

## What the comparison decides

The exclusions concern immediate travel inferred from the
contact and corner order. Delayed signals, moving stations
and additional channels can change the thresholds. The
[local field response](../propagation/HOME.md) still needs
independent radial calibration. No range for a moving
charge or gravitational coupling follows from these paths.

The verifier at receiver 1279 introduces new bits at every
departure close in the preceding 21 writes and propagates
them forward. It checks both lag tables without a backward
search, all 4,096 vertex determinants by integer Cayley–Menger
matrices and all rate cycles by maximizing products along
walks. Run from the repository root.

~~~sh
p=model.candidate_laws.unison_shuttle.transit
set -- ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010 ../runs/shuttle-L3-919006 ../runs/shuttle-L3-1020040
python -m "$p.ranges" "$@"
python -m "$p.audit_ranges" "$@"
python -m pytest -q model/candidate_laws/unison_shuttle/transit/test_ranges.py
~~~
