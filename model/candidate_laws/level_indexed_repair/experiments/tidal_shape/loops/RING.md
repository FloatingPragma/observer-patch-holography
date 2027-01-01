# How much can a relay age between two receipts?

**2b · Observer comparison, bounded Level 202, q97, seed 1477.**
Use the [two units released at 12](SOURCE.md) under level-indexed
repair v0.1. On B, observer 7 receives two payments. Between them
a relay can count **eight** local receipt intervals. If every
receipt ticks off one common unit of proper time, the relay ages
by at least eight units while 7 ages by one. This is a prediction
for an independent clock comparison. The books contain the order
and the counts. Physical durations and the final law remain open.

## What do the readers compare?

Number each observer's new receipts from one. Match the issues
and arrivals on each directed link by occurrence. From each payer's
last receipt before issue draw a causal link to the recipient's
arrival. Keep the local order too. On B the following chain starts
at 7's first receipt and ends at its second. A dash within a pair
of numbers denotes a local stretch at one home.

~~~
7(1) → 0(3–4) → 5(5) → 12(3) → 25(2) → 42(1) → 67(1–2)
 → 94(1–2) → 67(3) → 44(2–3) → 27(3) → 46(1–2) → 27(4)
 → 12(5) → 5(6) → 14(4) → 29(2) → 48(1) → 75(1–3)
 → 48(2) → 29(3–4) → 14(5) → 5(7) → 0(5) → 7(2)
~~~

The relay intervals are at 0, 67, 94, 44, 46, 75 twice and 29.
No travel speed or response time enters. Causality of the links in
the proposed geometry matters. An effective cone that excludes some
of the payments needs a fresh test on its own links.

## Allow each observer its own rate

Consider any common Lorentzian description on this domain with finite
time separations. Each observer follows a timelike path and registers
the indicated events in order. For each observer $u$ with at least two
new receipts let $m_u$ be its shortest proper gap. For a consecutive
pair let $g$ be the proper duration on that observer and $D$ the
supremum of the durations available on causal paths between that pair.

On B, for some pair,
$$
  \frac{D}{g}\,\frac{g}{m_u} > 3.160160 .
$$
Thus if every observer maximizes duration between adjacent receipts,
some observer's gaps differ by more than that factor. If each counts
uniform proper gaps in its own unit, some observer ages by less than
$1/3.160160$ of the available duration. Neither factor is measured.
Both can contribute. There is no inference of curvature here.

To prove the bound, assign positive integer weights $w_u$ to selected
observers. Give each of their local gaps that weight and every other
edge weight zero. Let $L_u$ be the greatest path weight between any
two consecutive receipts at $u$. Pick a weighted observer minimizing
$m_u/w_u$. Follow a maximizing chain between its endpoints. Every
local gap at $v$ contributes at least $w_v m_u/w_u$ of proper time.
Connecting the segments by causal paths gives
$$
 D/m_u \ge L_u/w_u \ge \min_v L_v/w_v .
$$
This argument adds durations of successive segments in one account.
It requires no shared time origin. For B use 0, 5, 25, 27 and 29.
The [checker](ring.py) starts with ones and replaces the weights by
their longest path values 48 times. It checks the last inequality
with rational arithmetic. Convergence of the iteration is unnecessary.

| Release | Active books | Payments between them | Lower bound | Upper witness for scalar dates |
|---|---:|---:|---:|---:|
| A and C separately | 49 | 134 | 5.664389 | 5.664390 |
| B | 53 | 111 | 3.160160 | 3.160161 |

A and C share the new receipt graph. A unit per receipt gives a relay
of nine gaps at 129. Adjacent receipts without an intervening issue
occur at 0, 65 and 127. Allowing each such pair to count
as one registration or two gives eight choices including the original
order. In every case the nine-gap result holds for the remaining events
and the weighted bound exceeds 5.169048. B has no such pair. The bounds
depend on the graph of payments used. They do not rank physical clock
quality across preparations.

## How sharp is the order test?

An alternative, purely scalar question assigns increasing real dates
to receipts so every payment goes forward. For such dates let $R$ be
the largest within-book ratio of longest gap to shortest. The path
argument adds ordinary date differences, hence gives the same lower
bounds on $R$. For upper witnesses also allow index zero for a mark at
the cut in each book. Use the integer gap floors in the checker, found
by a feasibility search. Enforce each floor, the corresponding cap
times that floor, and a margin of one on each payment. Propagating the
difference inequalities gives dates that the checker tests directly.
These are examples of translations of receipt counts. They supply no
physical clock or issue dates.

Why combine observers? Retain the 19 payments within the B ring
5, 12, 27, 46, 31, 14. Each adjacent pair in isolation admits weakly
ordered payment dates with every gap between one and two. Perturb by
a small positive multiple of a topological ordering to make every
payment strict. Yet the ring as a whole requires $R>1+\sqrt3$.
Write $x,y,z$ for 5, 12 and 27. The books alone give
$$
 z_1<y_2<x_3<x_5<y_3<y_4<z_2<z_4<y_5<x_6 .
$$
With $m=\min(m_x,m_z)$ for the shortest scalar gaps, the stretch
$y_2$ to $y_3$ gives $Rm_y>2m$. The stretches $z_1$ to $z_2$ and
$x_5$ to $x_6$ give $Rm>2m+m_y$. Thus $R(R-2)>2$.

For sharpness let $s=\sqrt3-1$. These limiting dates satisfy all
19 weak inequalities and have largest gap ratio $2+s$. Read from
index zero.

| Home | Limiting dates |
|---|---|
| 5 | $-3,-2,-1,0,1,2,4+s,5+s$ |
| 12 | $-2-s,-s,0,2,2+s,4+s$ |
| 27 | $-1,0,2+s,3+s,4+s$ |
| 14 | $-1,0,1,3+s,4+s,5+s$ |
| 46 and 31 | $5/2+s,3+s,7/2+s$ |

The same perturbation makes these dates strict. Run **python -IBS ring.py**
to check a strict rational example below 2.73205081 and both full bounds.
See [source replay](SOURCE.md) for regeneration of the original books.
