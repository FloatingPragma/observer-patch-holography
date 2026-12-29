# The field of signed returns

**Signed returns v0.1 · 1 and 2a.** The extra memory in this
[experiment](README.md) gives the finite classical step in
[The field on the patch](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1095-L1130)
on a local triangular chart. Its coefficient is a known design target.
The final OPH law remains open.

## What follows from comparing three reports?

Write $q_i$ for the value sent by author $i$. Relay $v$ receives three
values. Let $x_{vi}$ be the balance it sends back to $i$. With $+$ marking
the next value on that direction the [local rule](service.py) gives

$$
 x^+_{vi}=x_{vi}+q_i-\tfrac13\sum_{j\sim v}q_j,
 \qquad q^+_i=q_i-\tfrac13\sum_{v\sim i}x^+_{vi}.
$$

Match reports by their order among nonblank payments on each directed
contact. The next reply requires all three requests, and the next request
requires all three replies. Induction therefore matches equal comparison
indices wherever the reports exist. There is no common time of arrival.

Each relay joins its three authors in a triangle. Orient each comparison
edge once, keeping the relay as part of its identity. Put
$(Cq)_{ij}=q_i-q_j$ and $E_{ij}=(x_{vi}-x_{vj})/3$. Subtracting two
reports cancels the mean. The three balances at a relay sum to zero, so
the two incident contributions to the divergence at $i$ there sum to
$x_{vi}$. Consequently

$$
 E^+=E+\tfrac13 Cq,\qquad q^+=q-\tfrac13 C^\top E^+.
$$

Start the paper's step at $(b,E)=(q,E^+)$. It first updates $b$ to
$q^+$ and then adds $Cq^+/3$ to $E^+$. This is precisely the next pair
of readings. The lag of one reply matters. No chart or matrix appears in
the [local comparison](service.py).

For a complete star, eliminating the returns gives

$$
 q_{n+1}=2q_n-q_{n-1}-C^\top Cq_n/9,\qquad q_{-1}=q_0 .
$$

The [chart check](chart.py) starts from one ordered triangle and extends
it through common neighbours. It verifies a bijection on each disk and
all six neighbours of every interior author against the triangular grid.
The radii are 3, 5, 9 and 10 in the [table order](README.md). Only there
do we use the regular six-neighbour operator. The chart identifies
comparison edges with the edges in the paper's local stencil. It supplies
no global identification with the sphere's face centres or proper lengths.

With no memory, $q_{n+1}=(I-C^\top C/9)q_n$. The first update agrees in
both experiments. For a unit pulse the centre reads $1/3$ and each
neighbour $1/9$. The second centre forecast with memory is
$2/3-1-2/9+6/81=-13/27$. The control gives $5/27$. The
[forecast test](field.py) uses the previous two centre reports and
the six peer reports. It checks the replies separately.

## Stability before loss

Use the ordinary sum of squares for authors and one third of the sum of
squares for directed balances. Let $Bq$ be the list of differences from
the relay means. Copying an author to three doors preserves its norm in
the weighted space. Removing a mean is an orthogonal projection. Thus
$\|B\|\le1$ and on zero-sum triples $B^*x$ is the author's mean return.
The updates are $x^+=x+Bq$ and $q^+=q-B^*x^+$.

Between a reply and the author's next report the quantity

$$
 H(q,x^+)=\|q\|^2+\|x^+\|^2-\langle x^+,Bq\rangle
$$

is at least half the sum of the two squared norms. Substituting
$q^+=q-B^*x^+$ gives the same sum with $q^+$ and a positive cross
term. Substituting $x^{++}=x^++Bq^+$ then restores the negative sign.
The updates can be undone in reverse order. These conclusions require
complete comparisons. For a localized pulse the support grows at most
one comparison edge per update. The [test](field.py) checks $H=1$
until this support first lacks a required ticket. This is a quadratic
invariant of the response. A work or heat measurement needs its own
calibration.

## Where the wave stops

Let $D$ be the shortest number of doors from a working register to a
collector. Label the opening reports by stage zero, replies by stage one,
the next reports by stage two and so on. A stage $k$ report requires
stage $k-1$ from every neighbour. Taking a shortest path shows $k<D$.
This bounds the signed traffic even with arbitrary funding.

With four units initially, the bound is sharp on every working contact.
Lane zero can pay through all three doors at opening. A register eligible
for the next stage receives all three preceding payments by induction.
It kept at least one unit, so it can issue through all three doors.
[Replay](experiment.py) checks the bound at both stocks and equality at
stock four. The largest $D$ is respectively 22, 19, 28 and 22.
The integer denominator divides $3^k$ at stage $k$. This register uses
variable precision and has no claim to fit the ordinary five-bit label.

There is a limit even if the [complete-screen opening](../level_indexed_repair/opening.py)
is extended to finer levels with the same collector recipe. At level
five or higher each triangle five refinements above the working homes
contains a contiguous block of $4^5=1024$ descendants by the
[child order](../level_indexed_repair/screen.py). At least three have
index 139 modulo 257. The protected homes 0 and 1 miss this residue.
At most one of the five protected sources is in this block because
they occupy different base faces. At least one collector survives.

Within a triangular block of side 32 any two small triangles are at most
62 side crossings apart. Index the upward triangles by nonnegative triples
of sum 31. Transferring one unit between two coordinates takes two crossings
through a downward triangle. Downward triangles have triples of sum 30
and the same transfer rule. For opposite orientations, first step from
the downward triple to an upward neighbour by adding one in a coordinate
where it falls short of the target. At most 30 transfers remain. Either
register lane is absorbed at the same collector.

Thus this fixed placement scheme gives a uniform bound on the number of
successive complete comparisons. Finer screens alone cannot supply
arbitrarily long histories for this decoder. The argument concerns this
memory rule and placement. It does not bound ordinary payments, other
readers or a change in where collectors are placed.
