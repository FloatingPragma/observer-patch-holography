# What can two regions measure at their common boundary?

Observers 0 and 7 keep their last numbered doors, as do observers 33 and 65. They compare their entries at a paid issue of a particular door of 33. The two links across the cut, 0–33 and 0–65, carry enough information to predict both pairs' distributions. A signed count on each link and a count of repeated crossings in the reverse direction suffice. The [preregistered](PLAN.md) predictions held on **3,888 new paid purchases**. The test also distinguishes the entropies assigned by the two sides to that same interface.

### The crossing measurement

Count the mean net crossings into 33 and 65, denoted by $J_{33}$ and $J_{65}$. Count every crossing from 33 back into 0, including ones followed by another crossing into 33. Call its mean $K$. Each average is per marked purchase ending at door 0 of 33. The sender's issues and the other endpoint's receives give identical counts in every purchase. Here is the [archived four-panel calibration](forecast.json) on the 54 recurrent settings per panel.

| Payer | Marked settings | $J_{33}$ | $J_{65}$ | $K$ |
|---|---:|---:|---:|---:|
| 0 | 9 | 1 | 0 | 1/9 |
| 7 | 3 | 1 | 0 | 0 |
| 33 | 21 | 0 | 0 | 3/7 |
| 65 | 3 | 1 | −1 | 0 |

If $q_u$ is the fraction of marks funded at $u$, every state-independent stationary donor mixture gives
$$
q_{33}=1-J_{33},\qquad q_{65}=-J_{65},\qquad
q_0=9(K-3q_{33}/7),\qquad q_7=1-q_0-q_{33}-q_{65}.
$$
The signed counts follow from conservation between the funding and the terminal issue. The reverse counts depend on the actual route a unit took. Combining the inferred $q$ with the measured door distribution for each donor fixes both regional distributions. The census gives identical donor fractions and regional door frequencies at the two separately numbered clocks for this family, so door 0's calibration predicts door 1 as well. At door 1 alone all four directional means are identical for purchases funded at 0 and at 7. Door 0's reverse count distinguishes those two sources. The laboratory supplied the cut of each paid purchase, four enrolled homes and the funding programs. Source labels and next-purchase probe readings are unnecessary for applying the calibration.

| Registered drive | New purchases | Marks on each clock | Measured crossings at door 0, in order 0→33, 33→0, 0→65, 65→0 | Inner / outer entropy (nats) |
|---|---:|---:|---|---|
| $t=1/8$ | 1,728 | 288 | 185, 86, 59, 62 | 1.897029 / 1.091449 |
| $t=-1/10$ | 2,160 | 360 | 265, 94, 67, 118 | 1.856502 / 1.094257 |

These are exhaustive counts for the registered drives. The books predicted from the crossing means agree with the separately read local door entries in every bin, including the unreachable inner outcome. [First bank](plus-books.json.gz) · [Second bank](minus-books.json.gz) · [Independent reading](read.py)

### Can one area term balance both regional entropies?

Let the four donor weights be $(1,1,1,1)+t(-3,9,1,-7)$. At each numbered clock the marked frequency per purchase stays $1/6$. The mean total net flow across the common cut stays $1/3$. The separately purchased [work ranges](../../../work_area/README.md) are identical at all recurrent settings. Hence their four-home affine volumes, including the two halves in the same midpoint construction, stay fixed. This last conclusion concerns that particular work ruler.

At $t=0$ the outer pair's possible last doors have multiplicities $(12,12,12)$, and its Shannon entropy has derivative zero. In the inner pair, the reference multiplicities in lexicographic order are $(7,7,10,3,3,0,2,2,2)$ out of 36. Their variations in the same units are $(-13,-13,14,3,3,0,2,2,2)$. Consequently
$$
H_{\rm in}'(0)=\frac{26\log 7-14\log 10-6\log 3-6\log 2}{36}
=0.211303\ldots,\qquad H_{\rm out}'(0)=0 .
$$
If both pairs of observers assign **one geometric interface** $A$ and impose $H'_j+\eta_j A'=0$ there, with finite nonzero area coefficients, the outer equation forces $A'=0$ and the inner equation excludes it. This excludes the proposed assignment even if the sides use different constant units. Exterior boundaries, entropy exchange with the funding apparatus, and additional degrees of freedom can contribute to a physical regional balance. The argument tests only an assignment that holds all such terms fixed.

There is also a comparison with each face's signed current held fixed separately. In the earlier [balanced](../../continuous/books.json.gz) and [active](../active-books.json.gz) programs those currents are $(5/12,-1/12)$ on each bank. The entire outer last-door distribution is identical. The reverse count $K$ falls by $1/72$ while the marked share of donor 0 falls by $1/8$, with the same share going to 7. More generally, with both face currents fixed, a transfer from 7 to 0 changes the inner probabilities of 00, 01 and 02 by $(1/3,1/3,-2/3)$ per unit transfer. The gross reverse current therefore measures the local susceptibility $dH_{\rm in}/dK = 6\log(10/7)$ at equal funding. This coefficient is derived from the paid traffic and the reference counts. It supplies a test of which boundary records carry regional entropy, in the units of this apparatus.

### Which facts can both sides identify on one marked purchase?

Let $X$ be the last doors at 0 and 7, and $Y$ the last door at 65, at a specified door mark of 33. The equal-funding census gives the following three counts for $Y=0,1,2$ at each $X$.

| Inner doors $X$ | 00 | 01 | 02 | 10 | 11 | 12 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|---|---|---|
| Counts for the three outer doors | 3,2,2 | 3,2,2 | 4,3,3 | 1,1,1 | 1,1,1 | 0,0,0 | 0,1,1 | 0,1,1 | 0,1,1 |

Each held drive has those same 21 possible pairs. When the inside reports 02, every outside answer occurs. Therefore any two functions of the separate last-door readings that agree on **every single mark** must take one constant value. The signed transfer from 0 to 33, in contrast, has an issue and a matching receipt that both parties can identify. Over repeated marks the last doors convey statistical information about each other. Their mutual information $I=H(X)+H(Y)-H(X,Y)$ was 0.069058062 nats on the positive drive and 0.083704657 on the negative drive at either clock. A retrospective check of both held journals reproduced every joint count from the earlier calibration on four panels. [Independent paired-journal reader](shared.py)

At equal funding the slopes of $H(X),H(Y),H(X,Y)$ along the registered $t$ direction are respectively $0.211303216$, zero, and $(8\log2+4\log3)/36=0.276100739$ nats per unit $t$. Thus $I'=-0.064797523$. When both signed face currents are held fixed separately and $K$ increases by transferring marked share from 7 to 0, the three slopes per unit $K$ are $6\log(10/7)$, zero, and $2\log3$. The shared statistical information decreases in this comparison too. A claim about the source of excess gravity must identify which of these measured functions its entropy premise uses, and connect it to the independently surveyed area on the same preparation.

### Remaining physical premise

The [finite gravity implication](../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean) needs a proper ball with a measured area variation and the entropy or stress of that same preparation. These four homes establish a regional information and transport measurement. They leave open which additional measured degrees of freedom supply the physical entropy and which instrument fixes the area of a proper ball. A useful next comparison would keep the signed traffic fixed while changing $K$ and read an independent range/angle survey and exchanged energy on that very preparation. Its records must distinguish an internal interface change from a change at another boundary or in energy exchanged with the funding apparatus. The work-based ruler already gives an unchanged interface in that comparison.

Replay with `python3 -IBS forecast.py` and `python3 -IBS read.py`. Run `python3 -IBS shared.py` for the joint table and entropy slopes. In the native numerical environment `python3 -IB acquire.py` regenerates both sets of paid journals byte for byte.
