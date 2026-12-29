# Three independent observers compare the two recoil exits

At either Level 202 catcher, three outside observers can each identify a *different* member of the same trio as the weakest source of paid receipts. The trio consists of the catcher and the two monitors to which it actually steers the released surplus. If weaker signals imply larger distances for each observer, the trio cannot lie on one straight line. A stronger, common range calibration would give a quantitative test for an independent mechanical impulse meter. [Original steering experiment](../README.md) · [Four paired captures](../../README.md) · [Survey plan](PLAN.md)

### Who measures what (2a, 2b)

Read each row around the mounted circuit. O is the direct catcher, X receives its science payment on the initial door, and Y receives it when an earlier funded turn changes the door. W2, W3 and W4 use their own incoming receipts as counters.

| Mounting | O | X | W2 | W3 | W4 | Y |
|---|---:|---:|---:|---:|---:|---:|
| Level 202, A | 33360903 | 33360898 | 33360921 | 33360926 | 33360925 | 33360900 |
| Level 202, B | 32674310 | 32674307 | 32674328 | 32674335 | 32674332 | 32674309 |
| Complete Level 1, A | 48 | 55 | 52 | 59 | 62 | 57 |
| Complete Level 1, B | 11 | 28 | — | — | — | 50 |

Pay through all three doors of each survey station on separate copies. Level 1 B has the original steering recipients, but the two-contact neighbourhoods reached from X and Y while avoiding O have no common midpoint for the proposed four-contact bypass. The calibration cannot be transferred to this mounting simply by renaming the payees. [Earlier placement control](../../beyond_ring/README.md)

Run each emitter first or second on the continuing paired release, cross the initial and pre-turned door with the current emitter on or off, and stop at the science cut. These 16 preparations per level retain the original science receipts. Both Level 202 physical collars reproduce them byte for byte. On complete Level 1 every station's ordered issues and receipts, including peer identity under the mounting correspondence, match through the same cut.

On each successful circuit, price the next issue at each station on disposable copies. Supply one resident to each vacancy at the cut. This costs no issued ticket. Hold service outside the six and fund one donor at a time on separate continuations. Buy 40 admissions twice without resetting the ready doors. Every payment uses the ordinary ready door. The second batch restores each of the six doors and stocks to their values at the start of that batch. All 144 held donor columns, after 144 warm-up columns, yield the same cyclic **issue** counts of 54, 21, 9, 6, 9, 21 relative to the donor. The three unfunded witnesses can use arrivals alone.

| Counting observer | O funded | X funded | Y funded | Weakest |
|---|---:|---:|---:|---|
| W3 | 6 | 9 | 9 | O |
| W4 | 9 | 6 | 21 | X |
| W2 | 9 | 21 | 6 | Y |

Withholding the current emission removes its science payment. In all 12 matched on/off comparisons the held six-by-six table of counts agrees exactly. In every pair the initial prices, vacancy fills and ordered calibration books differ. The witnesses measure their mounted apparatus in the same region. Source identity, aperture and grants are supplied. No common clock is used. For the collinearity test, each witness may have its own decreasing response to distance. In a stationary Euclidean description the middle of three collinear points can never be strictly farther from any fourth point than both ends. Each proposed middle has a witness that rules it out.

### What angular calibration would imply for momentum

Suppose one common strictly monotone range calibration applies to the fifteen distinct station pairs throughout the survey and science comparison. Write $s<t<u$ for the squared spatial ranges at the three increasing cyclic separations. In a Euclidean reconstruction of dimension at most three the centered Gram matrix must be positive with rank at most three. Its nonconstant eigenvalues are

$$
(t+u-s)/2\quad(2),\qquad (s+t-u)/2\quad(2),\qquad(2s-2t+u)/2\quad(1).
$$

Parentheses give multiplicities. The first pair is positive; the second must vanish for the rank bound. Thus $u=s+t$ and $t\le3s$. The angle at O between X and Y has cosine $1-t/(2s)$, giving **$60^\circ<\theta\le120^\circ$**. Both endpoints as limits are sharp. For example, unit-radius regular hexagon coordinates with alternating heights $+b,-b$ give $s=1+4b^2$, $t=3$, $u=4+4b^2$ for $0\le b^2<1/2$.

Now add the [two-body stopping hypotheses](../README.md). For each partner order the incident momentum must be the same across the two deflector settings; for each setting both outgoing momenta must lie on its calibrated sharp axis. Let $\Delta P$ be the change of incident momentum vector between partner orders and $\Delta J_s$ the associated change in total apparatus impulse at setting $s$. Conservation puts $\Delta P\pm\Delta J_s$ on that setting's axis (the sign depends on whose impulse is counted). The two unoriented axes are separated by at least 60°, so at least one makes an acute angle of at least 30° with $\Delta P$. Its impulse change is at least $\|\Delta P\|/2\ge(p_H-p_L)/2$. The [terrestrial mass assignment](../../SPEED.md) predicts $p_H/p_L=4.09388$, so **at least one setting must exchange an order-dependent impulse greater than 30.36% of $p_H+p_L$**. Different incoming bearings in the two orders are allowed. The weights and a sharp inertial bearing have yet to be measured on the science records; OW-02 stays Conditional.

### A work ruler that the records exclude

Divide each held issue count by 120 to obtain $H_{ij}$, the complete turns per unit grant. Using $H_{ii}+H_{jj}-H_{ij}-H_{ji}$ as squared distance gives $s=11/20$, $t=3/4$, $u=4/5$. It misses $u=s+t$ by $1/2$ in these units. Even allowing every pair a different correction, some squared distance must change by at least **5/34 (14.7%)** to admit a Euclidean fit in three dimensions. Indeed the fourth Gram eigenvalue is $1/4$. Relative errors bounded by $\eta$ change its operator norm by at most $\eta(2s+2t+u)/2$ by double centering and the symmetric row-sum bound. A rank-three Gram matrix must lose that fourth eigenvalue. This excludes a direct identification of this mounted work ruler with physical squared range. Independent range and impulse standards are still needed.

Run `python3 -IBS read.py` for the [bilateral receipts](books.json.gz), cross-level comparison and exact Gram calculations. Run `python -IB acquire.py` in the simulator environment to reproduce both Level 202 collars and the full Level 1 sphere. [Reader](read.py) · [Acquisition](acquire.py)

Both receivers can launch return pilots from their captured work. Changing when the guides pass the pilots reverses all four arrival orders. [Reciprocal paid survey and route controls](reciprocal/README.md)
