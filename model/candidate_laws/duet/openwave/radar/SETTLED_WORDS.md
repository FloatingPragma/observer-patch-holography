# Consecutive reports after settlement

## 2a · What can a listener count on one history?

After [cancellation](matched_order.py) take all singles, a fixed stable
edge record and four spare halves. Use free [Duet](../../SPEC.md) offers.
At home 11 count **all its reserve questions**, even waits and empty
offers. Alternatively, let the five participants on **one** face
compare their incoming prices at successive questions of that face,
including waits. Face 2 has homes 7, 11, 12, 16, 17. Faces 6 and 8 have
8, 12, 13, 17, 18 and 9, 13, 14, 18, 19 respectively. Those last two
comparisons require no record from 11. The index in each series counts
the listener's questions. It measures no global duration.

Write $x_i=2Q_i-6$. Every placement of four halves has limiting
frequency $1/\binom{23}{4}=1/8855$ at incoming questions, for any of
these series. A listener sees only a projection of it. For **each**
specified five-price tuple with $\sum_{i\in f}x_i=k$, the other fifteen
homes allow $\binom{18-k}{14}$ completions.

| Halves on the face | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Completions per tuple | 3060 | 680 | 120 | 15 | 1 |

When the face holds four, the tuple identifies the full placement.
The same applies to $x_{11}=4$ at 11. In the eight cases with arbitrary
T or D at 2, 3, 4 and D elsewhere, 11 and its neighbours are D. The
limiting fraction of 11's reserve questions starting at four and
successfully paying a **specified** neighbour is
$e^{(2\gamma-8)/16}/(6\cdot8855)$, about $0.000015836$. The six
directions are equally offered, and the two prices sum to eight.

The results extend the [one-question proof](../OUTSIDE_WORK.md) to
**every fixed finite sequence** of reports, including overlapping
pairs. The single-price counts above cannot distinguish these eight
patterns. The next report conditional on the first can depend on the
pattern through intervening activity.

## 1 · Why the stationary weight is unique within a pattern

Fix a T or D assignment at every home. For each of the 8,855 placements
use the same product of normalized $B_i=\exp(-G_i/16)$ restricted to
its indicated block. Here $G_i$ is the hand score operator, with T
scores $0,1,1$ and D scores $\gamma,\gamma$. Thus normalized D is
$I_2/2$. Give each placement equal weight and call the family $\rho$.
For the unnormalized $B_i$, the ready filter $M$ gives
$M B_i M^\dagger=e^{-Q_i/16} I$. The wait filter $W$ gives the
remainder. Quiet turns preserve this ready identity. For payments the
reverse offer has the same weight and the summed pair price is
unchanged. Block normalizations agree in both directions. Hence the
full proposal channel $C$ preserves $\rho$, as in
[stationary reciprocity](../CIRCULATION.md).

Here is an algebraic check of uniqueness, including D where the
clock alone is degenerate. Let $C^*X=X$ for a family of effects on
the joint hands. For branches $A:x\to y$ including proposal weights,

$$
\sum_{A:x\to y}(X_y A-A X_x)^\dagger(X_y A-A X_x)
= (C^*(X^\dagger X))_x-X_x^\dagger X_x .
$$

Sum over all branches out of $x$. Averaging over the faithful $\rho$
makes the right side zero. Each branch therefore intertwines the two
effects. On any reserve edge wait/wait and ready/wait stay at $x$ and
are invertible. Their quotient resolves local score projections since
$|M/W|$ increases strictly with score. Thus $X_x$ commutes with each
filter. Cancel the filters on both-ready quiet loads to expose every
edge turn.

With the [port matrices](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) write $J_p=P_p$
on T and $J_p=-Q_p$ on D, where $P_p,Q_p$ are rank-one projections.
The edge turn is the exponential of $i\pi/6$ times
$J_p^{(i)}-J_p^{(j)}$. The five possible integer eigenvalues from
$-2$ to $2$ have distinct phases, so interpolation recovers this
difference. Taking its bracket with a second incident difference
isolates $[J_p,J_q]$ on their common home alone. Bracket again with
the first difference to isolate $[J_p,[J_p,J_q]]$ there.

Up to signs the two projections in their plane are
$\mathrm{diag}(1,0)$ and the ray of $(u,v)$ with $u,v>0$.
Indeed the squared overlaps for the distinct ports 0, 1, 5 are
$((1+1/\sqrt5)/2)^2$ on T and $(1-1/\sqrt5)/2$ on D.
The two brackets are proportional to $E_{12}-E_{21}$ and
$E_{12}+E_{21}$ on this plane and zero outside it. Products give
both diagonal units. Two rays span D. On T all three rays
span. In the original port basis each is a nonzero-eigenvalue line
of a skew cross-product matrix, so $z^\mathsf T z=0$ on that line.
Three distinct such lines in a plane would make this quadratic
identically zero there. A two-plane cannot lie in its one-dimensional
bilinear orthogonal complement.

Hence the pair planes give the full local matrix algebra at every
home, including when the other ends of the edges have different
types. Commutation forces $X_x$ scalar. Invertible reserve transfers
connect all placements since the graph is connected. The scalar is
common. By duality $\rho$ is the unique normalized fixed weight on
this pattern. This proof complements the [interval calculation](../FREE_INVARIANTS.md).

## 2a · The next question and overlapping windows

Split $C=R+S$ into marked and other proposals. The mark probability
$h$ is $1/100$ for reserve questions of 11 or $1/48$ for any one
specified face. Every marked payment has a marked reverse, so
$R\rho=h\rho$ and $S\rho=(1-h)\rho$. For report $a$ let $R_a$
retain that report and sum everything else on the marked question.
Define

$$
K_a=R_a(I-S)^{-1},\qquad K=\sum_a K_a .
$$

The series converges since every proposal has mark probability $h$.
These channels sum over any number of intervening unmarked questions.
$K\rho=\rho$ and $K^*X=X$ iff $C^*X=X$. Just before the next mark
the stationary average is $h(I-S)^{-1}\rho=\rho$. For two consecutive
reports the frequency is $\operatorname{Tr}(K_b K_a\rho)$, with trace
summed over placements. In particular a face report of **incoming
prices alone** leaves the stationary product conditioned on those
prices, since a stable face performs only the summed filters.
This average at such reports need not describe the first hit from
a specified opening. No hand is reset at a report.

For a word of length $m$ write $F=K_{a_1}^*\cdots K_{a_m}^*I$ and
$r=\operatorname{Tr}(F\rho)$. Uniqueness and finite dimension give
a bounded solution of $(I-K^*)L=F-rI$. Starting from any preparation,
let $\sigma_n$ be the conditional family after $n$ marks. Then
$\operatorname{Tr}(F\sigma_n)-r$ is a telescoping difference of
$\operatorname{Tr}(L\sigma_n)$ plus a bounded martingale difference.
The actual next-word indicator minus $\operatorname{Tr}(F\sigma_n)$
has conditional mean zero given the history through $n$. Split the
starting indices by their remainder modulo $m$. Within each class the
windows end by the next start, giving bounded martingale differences.
Their averages vanish almost surely by exponential tails and
summability. This proves the claimed frequency even with overlaps.
Take a countable intersection for all finite words and ratios for
conditioning events of positive frequency.

The limit ignores any finite prefix. Since all settled branches
preserve the blocks, cross-pattern coherences drop out of report
probabilities. A mixed opening yields a mixture of record laws.
A single long record can have a pattern-specific limit. There is no
uniform finite waiting-time or precision claim for rare words.

[Reproduce the local identities and placement counts](settled_words.py)

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.settled_words
~~~
