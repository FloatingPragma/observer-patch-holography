# Can the same four homes survey the area that balances their entropy?

On the two [regional funding runs](../README.md), the four homes can read a tetrahedral **work volume** with three yes/no questions about their last payments. They also record two-way signals on all three spokes. When 33 selects observations on its own numbered clock, the volume counter keeps its value but the simultaneous test of areas fails on every nonzero change of the registered funding mixture.

### Three payments measure a work volume

Ask whether 0 or each leaf last paid the other through their direct link. Denote the three yes/no readings by bonds 1, 2 and 3 at leaves 7, 33 and 65. At ordinary purchase closures both banks visit all 54 recurrent last-door configurations equally. A recurrent configuration is a spanning tree directed to the collector, with the parallel outlet doors distinguished. The [finite transfer-current identity](../../../../work_bonds/README.md) gives the joint probability of a set of bonds as the corresponding principal minor of the matrix of oriented work-displacement inner products. The independent [18-purchase range survey](../../../../work_area/README.md) gives that matrix from the six work ranges.

Each bond was present with frequency 5/9, each pair with 7/27 and all three with 1/9. Hence each spanned parallelogram has squared work area 7/27, and the squared volume of the tetrahedron is (1/9)/36. Its volume **1/18** and midpoint cut area **√(5/216)** agree with the range survey. The three-bond reading independently checks the volume. Assigning orientations for the midpoint area uses the work survey. These statements concern the geometry measured by work.

**What changes on 33's clock?** Mark a purchase only when 33 issues its terminal payment at door 0, or separately at door 1. Let the single-bond, pair and triple frequencies be $p_i,p_{ij},p_{123}$. In any real Gram interpretation of all these frequencies the squared off-diagonals must be $c_{ij}=p_i p_j-p_{ij}$. Writing $B=p_1p_2p_3-p_1c_{23}-p_2c_{13}-p_3c_{12}$, the three-dimensional determinant requires
$$
R=(p_{123}-B)^2-4c_{12}c_{13}c_{23}=0.
$$
At equal funding both marked books pass, with positive principal minors. Throughout the registered family $(1,1,1,1)+t(-3,9,1,-7)$ both clocks give $p_{123}=1/9$. Yet the paid census at each possible donor gives
$$
R=64t^2(1+t)^2/6561.
$$
This is positive everywhere except the balanced reference on the allowed interval $-1/9<t<1/7$. On the two held drives it is precisely 1/5184 and 4/50625. Even allowing complex Hermitian inner products would require $R\le0$. The invariant volume count alone would miss this failure. The criterion tests these specific journal questions as simultaneous minor readings. The [earlier joint entropy measure](../README.md) remains available.

### Which distances did the signals cross?

Every transfer in the 3,888 paid flights has a matching receive entry. Their only working links join 0 to a leaf. The table counts complete immediate returns 0→leaf→0 within one funded flight. Columns follow leaf order 7, 33, 65.

| Local sample | First drive | Second drive |
|---|---|---|
| All purchases | 75, 99, 123 | 195, 171, 147 |
| Door 0 of 33 | 14, 5, 59 | 22, 13, 67 |
| Door 1 of 33 | 5, 0, 32 | 13, 0, 40 |

Each whole drive also contains returns visiting another leaf through 0 in both directions. In start/other-leaf order (7,33), (33,65), (65,7) their counts were (34,18,2) and (2,18,34). On the door-1 sample there were none. These are actual issued and received tickets. Their durations still depend on turnaround and clock calibration. Even with known radial light times and symmetric propagation, a leaf-to-leaf journey via 0 measures the sum of two radii. It gives no straight chord or angle between the rays. With equal work radii the squared work chord divided by that squared path length is 3/10.

### A sharp area bound even if the radial and volume calibrations are granted

Suppose each work radius $r=\sqrt5/3$ really is a proper radius and the tetrahedron has proper Euclidean volume $V=1/18$. Name its displacements from 0 by $u,v,w$ in leaf order. Its common midpoint section has area $A=|u\times(w-v)|/4$. Project $v,w$ into the plane perpendicular to $u$. The separation $L$ of the two projected bearings, multiplied by $r/4$, gives $A$. Their determinant there has magnitude $D=6V/r$. Points in the disk of radius $r$ separated by $L$ satisfy $D\le L\sqrt{r^2-L^2/4}$. Indeed, the perpendicular distance of their midpoint from the origin along the normal to that chord is at most the square root.

This gives the **entire allowed interval**
$$
\frac{25-2\sqrt{55}}{648}\ \le\ A^2\ \le\ \frac{25+2\sqrt{55}}{648}.
$$
For attainability use projected points $(\pm L/2,D/L)$ and lift both along $u$ until their lengths equal $r$. This construction preserves all radial and routed lengths and the specified positive volume. The allowed areas run from about 0.1253 to 0.2479 in squared work-length units. The work section lies strictly inside at about 0.1521. Orientations remain distinguishable to an independent angular instrument. Measuring the transverse separation $L$ on the same preparation and fixing its length scale would select the section. Without the radial and volume identifications even these proper-area bounds are conditional. Connecting that selection and regional entropy with stress on a physical ball remains open.

This is a retrospective 2a/2b reading of the [first](../plus-books.json.gz), [second](../minus-books.json.gz) and [balanced](../../../continuous/books.json.gz) native books. Replay `python3 -IBS read.py` from this directory.
