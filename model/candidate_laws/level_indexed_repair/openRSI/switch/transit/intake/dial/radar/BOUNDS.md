# Whose records can change a flight comparison?

**2b · bounded Level 202 · q97 · seed 1477.** The [four-reader test](DISPATCH.md) uses 77, 106, 50 and 71. Add seven units per signed entry at 135 to the final dates on that page. In all 64 target settings (48 distinct signed histories), the comparison reverses. At $A_{12}$ and $B_{15}$ the prefix at 135 agrees. At $B_{17}$ it has two more entries than at $A_{14}$. Put dispatch 12 half a unit after $B_{15}$ and dispatch 14 half a unit before $B_{17}$. Every required strict comparison holds and $F_{14}-F_{12}=-1$. On other settings, adding the same nonnegative price preserves the pulse order by monotonicity.

[Replay](balance.py) · [Three observers](BALANCE.md) · [The 18 later purchases](WITHIN.md)

## An exact condition with all 317 other journals

Use the 18 later purchases separately. Each receipt $A_i$ at 131 from 170 has dispatch $D_i$ and flight interval $F_i=t(A_i)-t(D_i)$. Denote 170’s receipts from 135 by $B_j$. In units of 170’s local pulse increment $Q$, consider

$$
 t(A_i)=o+p(i-1)+f(A_i),\qquad t(B_j)=j+f(B_j).
$$

Here $p=P/Q>0$, the origin $o$ is free, and $f$ is one arbitrary function of the 317 other signed prefix lengths, nondecreasing under coordinatewise extension. All choices may vary by purchase. Require strict order on the signed histories, with no other assumptions on dispatch dates. Put nonnegative upper limits $x,y$ on $f(B_{13})-f(A_{10})$ and $f(B_{33})-f(A_{28})$ respectively. Both differences are nonnegative by prefix inclusion.

**Exactly when must flight 28 take longer than flight 17?** For 17 of the 18 purchases it suffices and is necessary that at least one inequality hold.

$$
 11x+7y\le4 \quad\text{or}\quad 11x+15y\le7.
$$

For the two buyers 27 and 46 only the first criterion applies. Outside the indicated region either sign or equality is possible.

**Proof.** $A_{10}\prec B_{13}$ adds five entries at 135 and three at 100. $B_{21}\prec D_{17}\prec A_{17}$ has matching outside prefixes at the two receipts. Thus $7p>8-x$. On the 17 purchases $B_{30}\prec A_{25}$ with matching prefixes also gives $15p>17-x$. Since $D_{28}\prec B_{33}$,

$$
 F_{28}-F_{17}>11p-12-y.
$$

Substitution gives the stated strict sign even at the boundary.

**Sharpness.** The replay prices each outside entry at 1,000 in normalized units except for the two groups of additional entries defining the differences above. In each group split the desired increase over the entries at 135 and price the remainder at zero. The replay checks every ordered pair of dated stops including paths through undated events. For weak order it places $D_{17}$ at $B_{21}$ and $D_{28}$ at the earlier of $A_{28}$ and $B_{33}$. For strict witnesses it moves the former later and the latter earlier by a small rational step.

* Weak order and equal flights hold at $(0,4/7),(1/8,3/8),(7/11,0)$ on the 17 purchases. The exceptional endpoints are $(0,4/7),(4/11,0)$.
* Strict witnesses have a negative difference at $(0,1)$ and $(1,0)$ and a positive one at $(0,0)$.

Normalize by each witness’s own $Q$ before taking convex combinations of the prices and dates. The weak witnesses interpolate along the boundary. For any caps beyond it, move radially inward to the boundary, then mix in a sufficiently small amount of a strict negative witness on a nonzero axis of the caps. Both caps still hold. Mixing with the strict positive witness gives equality. The witnesses test logical sufficiency of the caps. Their prices were chosen after reading the books.

## Two fixed prices on the twelve purchases without buyer 46

Keep a nondecreasing common function on the original four readers. Add fixed prices $c,d\ge0$ per entry at 135 and 100 respectively, still in $Q$ units. Now $x=5c+3d$ and $y=4c$. The exact condition reduces to

$$
 115c+33d\le7.
$$

The first inequality implies the second here. The individual limits are $7/115$ and $7/33$, or $7/148$ for equal prices. In this restricted family the replay verifies weak ties on both axis endpoints, strict negative differences at $(2/25,0)$ and $(0,1/3)$, and strict positive differences at zero. To reach larger **fixed** prices, add any residual price times the corresponding prefix length at every dated event. This preserves order and both flight gaps. For each of these two deliveries the recipient’s entire preceding book is already in the dispatch’s past. No other outside entry can be added by that receipt. Interpolating at the same prices therefore gives all three signs outside the bound.

An observer would need independent evidence for the allowed contributions before using a forced sign to infer a physical delay.
