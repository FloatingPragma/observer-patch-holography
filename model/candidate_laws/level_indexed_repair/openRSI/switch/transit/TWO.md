# Which two clock calibrations fit a finite record?

**2b · Exact criterion.** Compare two observers B and W. Each has a chain of receipts in each of finitely many trials. Retain the strict partial order of all comparable events, including paths through other observers. Different trials have free origins. Ask for real dates preserving strict order with every consecutive gap at each reader $X$ in its own fixed band $[L_X,H_X]$, where $0<L_X\le H_X$. Only these two readers have duration constraints. The date assignments represent a proposed comparison between clocks.

For the enclosure $B_i\prec W_j\prec W_k\prec B_l$ take the ratio $(k-j)/(l-i)$. Let $r_B$ be the largest such ratio on any trial, or zero if none. Define $r_W$ by exchanging names. Then a fit exists **if and only if**
$$
 H_B>r_B L_W,\qquad H_W>r_W L_B .
$$

Necessity follows by summing the gaps. For sufficiency, it helps to start with one rigid clock.

## Fix B first

Put $a=H_W/L_B$ and $b=H_B/L_W$. Thus $ab\ge1$. Date each B receipt by its index. Give W gaps in $[1/b,a]$. For each $W_j$, let $p_j$ be the largest B index known to precede it, and $q_j$ the smallest known to follow it. Omit a missing lower or upper restriction.

Starting at each finite $p_j$, extend a lower bound in both directions. Its value at $W_k$ is
$$
 f_j(k)=p_j+\begin{cases}
 (k-j)/b& k\ge j,\\
 (k-j)a & k<j .
 \end{cases}
$$
Each such bound lies strictly below every finite $q_k$.

* For $k>j$, B encloses $k-j$ W gaps in $q_k-p_j$ gaps, so $(k-j)/(q_k-p_j)\le r_B<b$. At $k=j$ strict order suffices.
* For $k<j$ with $p_j>q_k$, W encloses $p_j-q_k$ B gaps in $j-k$ gaps. Use $r_W<a$. If $p_j\le q_k$, the backward step already makes the bound strict.

Take the pointwise maximum, including an extra line of slope $1/b$ placed below all finite upper bounds. A maximum preserves both gap bounds, since each function satisfies the same lower and upper increment inequalities. Add a small positive constant to make the lower order restrictions strict. Finiteness gives room under all the upper bounds.

## Combine two fits

The first fit has B gap 1 and W gaps in $[1/b,a]$. Exchange roles for a second fit with W gap 1 and B gaps in $[1/a,b]$. Combine the dates with nonnegative coefficients $x,y$ solving
$$
 x+y/a=L_B,\qquad x/b+y=L_W .
$$
If $ab>1$ the two numerators over the common denominator $1-1/(ab)$ are $L_B-L_W/a$ and $L_W-L_B/b$, both nonnegative. If $ab=1$ both bands are rigid and the first fit scaled by $L_B$ suffices. The upper bounds in the combination are $x+by=bL_W=H_B$ and $ax+y=aL_B=H_W$. Strict order survives. Other events can be inserted one by one between their latest dated predecessor and earliest dated successor, using the original transitive order. Equal dates for incomparable events are permitted.

**Free units.** If only the spreads $K_X=H_X/L_X$ are prescribed, the two inequalities admit a positive ratio of units exactly when $K_B K_W>r_B r_W$. With both ratios nonzero the allowed range is
$$
 r_W/K_W < L_W/L_B < K_B/r_B .
$$
This is an open interval. The [48-train replay](README.md) tests both ends with actual inclusions and constructs dates by the maximum formula.

**Why just two?** A third constrained clock can put two disjoint lower bounds inside a single interval, each on a different reader. The [three-reader records](../RATIOS.md) give an example where every pair separately allows a smaller spread than all three together.
