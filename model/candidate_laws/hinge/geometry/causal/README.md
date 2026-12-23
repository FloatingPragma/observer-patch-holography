# The least shared order fits a 3+1 chart

[Geometry](../README.md) · [Journal](../../issued/signed_20.json.gz) · [Archive check](../../issued/verify.py) · [Integer coordinates](H321_3.txt) · [Results for 321](H321_checked.json) and [881](H881_checked.json)

**2b · Observer agreement.** All twenty authors in each signed history admit a common placement. Two events are strictly timelike in the indicated direction exactly when the books order them. Every incomparable pair is spacelike. The same coordinates work in flat spacetime and the expanding planar patch of de Sitter for every positive curvature radius. This establishes compatibility. Curvature and elapsed time are undetermined.

## Which comparisons enter

Project the archive onto one journal per author. A shared post is the same event in its two books. Match the pair of authors, the one-based bilateral ordinal and the entry, including direction. Repeated equal entries are distinct occurrences. The two page numbers may differ. Order consecutive local writes and retain only their transitive consequences, the [least shared order](../../../../../Lean/EventAlgebra/ObserverProtocol.lean#L127). This uses the convention that a page retains its predecessor. Hidden reads could add dependencies. The archive supplies the collection of books for comparison. There is no claim that one author collected all twenty.

| Domain | Events | Ordered pairs | Incomparable pairs | Extra links after dropping the final axis, at least |
|---|---:|---:|---:|---:|
| Opening, either seed | 4,061 | 7,788,843 | 454,987 | 124,862 |
| Full 321/signed | 270,557 | 36,582,328,707 | 18,081,139 | 6,535,346 |
| Full 881/signed | 270,557 | 36,582,328,707 | 18,081,139 | 6,535,346 |

The schedule repeats. Reuse of one fit tests another record at the same order. It provides no independent evidence for a curvature scale. The two histories are checked separately. The order test uses the decoded archive’s author pairs and entry indices. The [actuator check](../../issued/actuator.py) verifies the paired meaning of each entry separately.

## From local pages to all pairs

[books.py](books.py) merges author cursors only when both next entries match. Lexicographic tie breaking supplies one traversal. The code proposes 600 chains, each having a common exterior past and future. [verify.py](verify.py) then replays **every page** with fresh cursors. At event $r$ in a chain, the union of the two immediate predecessor histories must be precisely the proposed exterior past plus the earlier $r-1$ events in that chain. A partly seen other chain is insufficient unless all its members are accounted for in the union. This proves the compressed order by induction, independently of the compression algorithm. All local cursors must finish.

For row $(t,x,y,z)$ of the fitted certificate, assign the $r$th member of a chain of length $m$ the position

$$
(\eta,\mathbf x)=(t+r/(m+1)-T,(x,y,z)),\qquad 1\le r\le m,\qquad T=\max t+2 .
$$

Row order is the order of blocks returned by `extract("H321")[3]`. Within a block the events are strictly timelike. For each ordered block pair the verifier checks integer gaps $\Delta t>2$ and $(\Delta t-2)^2>\|\Delta\mathbf x\|^2$. Every incomparable block pair satisfies $(|\Delta t|+2)^2<\|\Delta\mathbf x\|^2$. These margins include every within-block split. Thus all 36,600,409,846 unordered pairs in each history are covered. Doubling spatial differences breaks at least 132,746,061 ordered pairs.

On $\eta<0$ either of the following metrics works.

$$
ds^2=-d\eta^2+d\mathbf x^2,\qquad
ds^2=\frac{L^2}{\eta^2}(-d\eta^2+d\mathbf x^2),\quad L>0.
$$

Straight segments stay in the patch. A future causal curve cannot cover more spatial distance than its conformal time difference. This proves both directions. With $t_c=-L\log(-\eta/L)$ the second scale factor is $\exp(t_c/L)$. The parameter $t_c$ has no calibration to an observer's clock. A positive conformal multiplier preserves all orders. The [OPH placement theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L342-L361) concerns forward preservation. The fitted certificate also reflects order, with free times.

## Tests of dimension

1. **Four linear orders.** [orders.py](orders.py) reconstructs the opening independently. Four columns of ranks are obtained by reversing assigned critical pairs in topological sorts. The short `COLORS` string stores those assignments. The verifier checks each permutation and the entire intersection of predecessors against the original journal closure. Eight events prove optimality. In home/page notation take $a=(11/15,5/20,7/20,9/18)$ and $b=(9/20,14/19,1/41,17/22)$. The only comparisons are $a_i<b_j$ for $i\ne j$. No one linear order can reverse two diagonal pairs without a cycle. Thus the Dushnik–Miller order dimension is four. This rules out a single causally convex 1+1 Minkowski patch with its two null coordinates. It does not determine physical dimension. [cone.py](cone.py) finds a positive dependence among the ten signed quadratic monomials of eleven differences in **those ranks**. Consequently no constant symmetric quadratic form on those ranks gives the correct signs. The fitted chart uses other coordinates.
2. **No affine reduction of this placement to 2+1.** [norm.py](norm.py) uses [305 opening pairs](norm.json) on 461 events. Pair indices refer to the sorted event keys in `orders.graph`. Let $J=\operatorname{diag}(1,-1,-1,-1)$, $Q$ a proposed symmetric form, $E=Q-Q_{00}J$. For coordinate difference $d$ require $s d^T Q d\ge0$, with $s=1$ on comparable and $s=-1$ on incomparable pairs, strictly on at least one whole class. For each row $i$ and choice of signs $\epsilon_j$, the checker expresses $Q_{00}+20\sum_j\epsilon_j E_{ij}$ as a positive rational combination of ten such pair expressions, including both classes. There are 56 identities since $E_{00}=0$. Choosing signs against the row yields $Q_{00}>0$ and $\max_i\sum_j|(Q/Q_{00}-J)_{ij}|<1/20$. The time direction is positive and the spatial block is negative definite by diagonal dominance. Hence rank four is necessary. Pulling a 2+1 Minkowski form back through an affine map has rank at most three. A nonlinear reassignment is a different question.

**A lower-dimensional alternative when topology is supplied.** For any finite order on $N$ events choose a strictly increasing integer height. Give each vertex of the cover graph a small surface chamber with a collar per incident edge. Scale the finite templates so the centre is within $\epsilon/4$ of every collar point, $\epsilon=1/(2N)$. Join adjacent collars by product cylinders of length $|\Delta h|-\epsilon$. A smooth gluing is possible with equal collar radii. In the ultrastatic metric $-dt^2+ds_{\rm surface}^2$, put events at chamber centres and times $h$. Each cover is traversable strictly within its height jump. For an incomparable pair with nonnegative time difference, the simple path obtained by erasing loops must contain a backward step. Its sum of absolute jumps is at least $\Delta h+2$. Even the cylinders alone need at least $\Delta h+2-(N-1)\epsilon$. Disconnected components can be joined by longer necks. Thus an arbitrary curved 2+1 construction can encode the same data by supplying extra geometry.

**Sampling remains open.** One uninterrupted block has 266,152 writes. Interior intervals of this block have ordering fraction one. The [four-volume limit](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L599-L623) uses its own sampling and diamond hypotheses, with ordering fraction 1/10. Counting scheduled trials as spacetime volume would need independent evidence.
