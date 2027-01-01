# When can two observers reuse their clock shapes?

**2b · level-indexed repair v0.1 · bounded Level 202.** The [registered experiment](README.md) supplies two chains of receipts, B and S, on each of two runs. Give the same indices to the same positions in each home’s identical ordinary books. This compares **positions in repeated records**. It does not identify events on separate copies. The final law remains open.

## A dimensionless test

The hypothesis is that each home can assign increasing dates to its own ordinary book. Give each a free translation and a free positive multiplier on each run. Allow different dates at every receipt and arbitrary dependence on the entire ordinary book, including later entries. The resulting dates on a run must respect both local orders and all reported precedences in one time coordinate. Impose no lower bound on travel time. The ordinary books omit incoming peer credits and intermediate laboratory marks.

For three increasing dates $x<y<z$, the fraction $(y-x)/(z-x)$ is invariant under translation and positive rescaling. On the forward records set

$$
p=\frac{B_8-B_5}{B_{10}-B_5},\qquad
q=\frac{S_{10}-S_4}{S_{11}-S_4}.
$$

On A the numerator interval of $p$ strictly contains that of $q$, and the remaining interval of $p$ lies strictly inside the remaining interval of $q$. Hence $p>q$. On C both containments reverse, so $p<q$. The two ordinary books cannot fix both fractions. The comparison needs no alignment of dates between runs.

The three strict comparisons already suffice with $B_9$ in place of $B_{10}$. Losing just the final report at B would leave that version. Losing both late advances in the measured control removes the contradiction.

## Exact criterion for two finite registrations

Use one common template per home with a fresh rate and origin per copy. The two chains must have the same respective lengths in both copies. Only the two local orders and the cross comparisons enter. For each S receipt $j$ on each run, find the allowable slots among the B receipts.

* The lower endpoint $l_j$ is the largest B index known at $S_j$, or zero.
* The upper endpoint $h_j$ is the number of B receipts before the first one known to follow $S_j$, or the entire B length if there is none.

Use reachability through every relay. Endpoints are nondecreasing. A slot $k$ places $S_j$ after exactly $k$ B receipts. Require $l_j\le h_j$. A tie between incomparable receipts is unnecessary. Strict constraints on a finite list permit an arbitrarily small perturbation of an origin to remove such ties.

Where the two allowed intervals are disjoint, write $+$ if the first run's interval lies higher and $-$ if the second does. Ignore overlaps. **A fit exists exactly when the resulting sequence has at most one sign change.**

### Necessity

Normalize each run's common coordinate by B's rate and origin. This makes B's dates identical on both. Write S's dates as $u_j$ and $a u_j+b$ with $a>0$. Disjoint slots force the sign of $(1-a)u_j-b$. An affine function on an increasing sequence changes sign at most once.

### Sufficiency

First choose B dates $1,\ldots,m$. At each $j$ take the larger of the two lower endpoints and clip it to each interval's upper endpoint. The two chosen slots are nondecreasing. They agree wherever the intervals intersect.

Choose signs at all the unforced positions to preserve at most one change. If no sign is forced, use $+$ throughout. In each chosen slot $k$ give S a date

$$
k+\frac{3j+e}{3n+3}
$$

where $n$ is the S length and $e$ is 1 or 2. At equal slots give 2 to the run that should lie higher, 1 to the other. At different slots either choice works. Both lists increase and all comparisons hold.

Let $F$ send the first increasing S list to the second by linear interpolation, extending at the ends by translations. It is an increasing bijection of the line. It has no fixed point if the signs never change and exactly one if they change once. For an empty S list there is nothing to fit.

There is one increasing relabelling of the line making $F$ affine. Here is the construction.

1. With no fixed point use the translation $G(t)=t+1$ or $t-1$ in the same direction as $F$.
2. With one fixed point send it to zero. Use $G(t)=2t$ if $F$ moves away from the fixed point on both sides, or $G(t)=t/2$ if it moves inward.
3. On each component away from the fixed point choose $x$ and its image $y$ in the corresponding component for $G$. Map the interval with ends $x,F(x)$ increasingly onto the interval with ends $y,G(y)$, matching the named endpoints. Extend this map $H$ by $H(F^k(t))=G^k(H(t))$ for every integer $k$. The iterated intervals meet only at adjacent endpoints and cover the component. A finite limit of the iterates inside the component would be a fixed point. At a fixed endpoint the extension tends to zero.

Relabel both copies, including the B dates, by $H$. This preserves every strict order and keeps B common. Since $H F=G H$, the S lists now differ by just a translation or positive scaling. This proves sufficiency. It supplies **existence**, with no requirement that an online reader infer these labels from an unknown menu.

### Smallest obstruction

Every failure already occurs on **three receipts at each reader**. Take three separated slots with alternating signs, at $j_1<j_2<j_3$. In each choose a B receipt strictly between the two placements of S, meaning that the two runs force opposite orders against this receipt. Those B indices increase strictly. For the first two, one run places the first B before both S receipts and the next B after both. For the last two the other run does so. Renumber the chosen receipts 1 through 3. Up to exchanging the runs the only possible pattern is

$$
B_1<S_1<S_2<B_2<B_3<S_3,\qquad
S_1<B_1<B_2<S_2<S_3<B_3 .
$$

This pair is realized by the measured receipts above. No smaller pair of chains can fail under these assumptions. The result uses reachability before restricting to the chosen receipts. Dropping relay entries before computing reachability can lose a comparison.

## Direct check on the controls

The [verifier](verify.py) computes the disjoint slots. On the forward pair they occur at S receipts 4, 10 and 11 with signs $+,-,+$. On the early trigger, reversed grants and simultaneous grants only 4 and 10 remain. For those controls use

$$
B=(-16,-15,-7,-6,-5,-1,0,5,6,7),\qquad
S=(-7,-5,-4,-3,-2,-1,0,1,2,3,8).
$$

Keep the B labels fixed and multiply S by two on C. Every positive report respects the resulting order. The dates are witnesses in arbitrary units. They do not measure durations.

An order-preserving coordinate can allow nonlinear conversions from local proper times. A clock could also use the peer reports, a local oscillator, the experiment's cuts or other information omitted from the ordinary book. The exclusion says nothing against these alternatives. In particular, containment of coordinate intervals along different histories does not compare the proper durations of two moving clocks.
