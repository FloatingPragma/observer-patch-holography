# Independent receiver clocks and the two equal port triads

**2b · Observer comparison.** Independent affine clocks with arbitrary offsets and positive rates do not rescue the bearing assignment. The same exclusion holds for station-specific increasing conformal labels with nonincreasing increments. In fact **only three within-station comparisons** are needed in addition to the order. At each $A_i$ compare the mean conformal increment of its first three intervals with the mean of its first 7,455. A ratio of at least 0.982 at each suffices. No shape restriction on the other four clocks is needed.

[Measured paths](result.json) · [Integer and rational checks](certificate.py) · [Lean inequalities](ClockGap.lean) · [Archive and common-clock test](../README.md)

## Domain and units

Use the Level 202 v5 receiver keys, horizons and manifest in the receipt. In a proposed representation let station $X$ have fixed Euclidean position and independent increasing labels $X(t)$ on its own consultation chain. Write $XY$ for the Euclidean range, in units with light speed one. Require the exact order in both directions. A threshold $k$ gives $Y(n+k)-X(n)\ge XY$ and $Y(n+k-1)-X(n)<XY$ where the events exist. These are order implications on fixed worldlines. They do not assume that a recorded count is a physical duration.

Write $M=B^-$, $P=B^+$, $K=3728$, $L=3726$. The archived $CP$ threshold is $K+1$, each $A_iM$ threshold is $L$, and every local spoke has threshold one. Use units with $CP=K$. This range is positive by strict increase and the two missed comparisons at offset $K$. Let $a_i=CA_i$, $r=BM$, $s=BP$, $D=MP$ and $d_i=K-A_iM$.

## Order inequalities

1. In either direction the two successive **missed** comparisons between $C$ and $P$ at indices $0,K,2K$ give $C(2K)-C(0)<2K$ and $P(2K)-P(0)<2K$. Inside these windows $K$ local round trips give $a_i,s<1$. The path from $P$ through $B$, with $K-1$ round trips to $M$ and back to $P$, gives $2s+2(K-1)r<2K$. Thus $r,s<1.001$.
2. There is a path $P(0)\to B(1)\to M(2)\to A_i(K)$ and a path $A_i(K)\to M(2K-2)\to B(2K-1)\to P(2K)$. Their lengths sum to $2(r+s+K-d_i)$. The same two missed comparisons bounding the $P$ window give **$r+s<d_i$**, without matching a time origin.
3. Put $A=A_i$. Since $A(0)$ does not precede $C(0)$, $C(0)-A(0)<a_i$. Also $A(7455)+a_i\le C(7456)$. The first window gives $H=A(7455)-A(0)<2K$. But $A(3)\to M(3729)\to A(7455)$ gives $H-[A(3)-A(0)]\ge2(K-d_i)$. Hence, writing $\rho_i=7455[A(3)-A(0)]/(3H)$,
   $$
   d_i > \frac{3K}{7455}\rho_i.
   $$
   This uses $0< A(3)-A(0)<H$. Nonincreasing increments imply $\rho_i\ge1$. Even $\rho_i\ge0.982$ gives $d_i>1.472$.

The path checker verifies every arrival and strict predecessor used, respecting the terminal index of each chain. It uses no additional origin.

## Why the angles contradict these paths

The [port check](../read.py) tests the assignment $\gamma=-1/\sqrt5$ for each pair of the three directions at $C$ and for the $M,P$ directions at $B$. The mean unit ray at $C$ has length $k=\sqrt{(1+2\gamma)/3}<0.188$. Some ray $i$ has projection toward $M$ at most $k$. Projecting $M-A_i$ on the unit direction from $C$ to $M$ gives $CM\le A_iM+0.188$. If $C=M$ this inequality holds directly. Thus $d_i\le D+0.188$ by the triangle inequality. This step also follows from [V5Bearings.project](../Bearings.lean).

Set $d=d_i$, $R=r+s$, $u=1.001$, $p=0.188$. If $d>1.472$, then
$$
 (d-p)^2\le D^2=r^2+s^2-2\gamma rs
 \le R^2-1.1rs
 \le R^2-1.1u(R-u)
 \le d^2-1.1u(d-u).
$$
The third inequality uses $(u-r)(u-s)\ge0$. The last uses $(d-R)(d+R-1.1u)>0$. Rearranging gives $d\le(1.1u^2-p^2)/(1.1u-2p)<1.472$, a contradiction. The same argument applies above this sharper bound, about $1.4713241$, since it too exceeds $1.1u$. Thus any unrestricted clock fit with those directions requires **at least one** $\rho_i<0.980752$. This is a necessary distortion. Its sufficiency is open.

## Control and scope

On the [changed-threshold control](../control.py), reduce only $CP$ by one in both directions. All 28 windows have clearance above 0.003 in that chart's own units. For stations $i=0,\ldots,6$ use
$$
 X_i(n)=n+(i-3)/10^4+i n/10^8-j(i+1)n^2/10^{13}
$$
with $j=0$ or $1$, retaining the extra origin at 3000. These independent affine or strictly concave clocks perturb any gap by less than 0.00255 and are increasing over all registered indices. Hence both fit the changed windows. The archived threshold remains 3729.

No physical propagation times, conformal increments or port-to-position rule were measured by this check. The exclusion applies in any Euclidean spatial dimension with fixed positions, the specified angular assignment and a faithful order. Motion, different bearing calibration or a different propagation law requires its own comparison.

## Replay

From the research repository root,

```sh
d=model/candidate_laws/reciprocal_seam_v5/research/holography/diamonds/bearings/clocks
python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.diamonds.bearings.clocks.certificate --check
python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/ClockGap.lean")
```
