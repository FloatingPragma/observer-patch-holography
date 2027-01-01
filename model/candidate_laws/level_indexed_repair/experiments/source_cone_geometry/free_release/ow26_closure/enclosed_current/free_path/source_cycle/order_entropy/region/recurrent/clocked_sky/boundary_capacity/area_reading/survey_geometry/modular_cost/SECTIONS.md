# A volume match that fails the three section tests

**2a and 2b · OPH-15 and OW-26.** On the [nested forks](FORKS.md) the measured turns give observers 0 and 33 identical local work rulers. At 0 the frequencies of all three contacts, all three pairs and the triple agree with the squared ranges, squared parallelogram areas and squared volume in this ruler. At 33 the same seven identifications at the same volume are possible **only for equal cycle weights**, even if 33 may choose an arbitrary new Euclidean ruler.

[Exact replay](sections.py) · [Signed books](forks.json.gz) · [Timing at 2](LATE.md) · [Work survey](../../../../../../../../../../../../../../tidal_shape/reply_area/three/README.md#from-two-books-to-six-predictions)

## What the turns predict

Use complete periods of 120 launches from 2 to 7 after the first 120, with the single deposit of 10,800 at 12. Count one turn for three issues, one per door. The turns at $(7,0,65,33,96,38)$ are $(47,21,7,9,3,3)$ on every cycle. For the work calculation take only these six homes and count the feeder as outside. On any interval restoring stocks and doors, the work response in turns per input is $M=(3I-T)^{-1}$ with $T$ their adjacency. Indeed three times the turn count at a home equals its outside inputs plus the sum of its neighbours' turns. The release measures the column for input at 7. The other columns follow conditionally from this balance and the supplied tree.

Order the arms at 0 as $(7,65,33)$ and at 33 as $(96,38,0)$. The passive branch ratios of turns to centre turns are $r=(1/3,1/3,3/7)$ at both. At 0 the 7 branch requires subtracting the 120 outside inputs, giving $(3\cdot47-120)/(3\cdot21)=1/3$. The other two ratios are $7/21$ and $9/21$. At 33 both leaves give $3/9$. Elimination of 7 and 65 gives $1/(3-1/3-1/3)=3/7$ for the branch through 0 without the drive.

Use squared work ranges $M_{ii}+M_{jj}-2M_{ij}$. Eliminating branches beyond the immediate neighbours gives the inverse response on centre and neighbours with diagonal $3,1/r_1,1/r_2,1/r_3$ and cross terms $-1$ on the spokes. Inversion and taking differences from the centre give the local Gram matrix
$$
G_{ij}=\delta_{ij}r_i+\frac{(1-r_i)(1-r_j)}{3-\sum_k r_k},
\qquad G=\frac1{30}
\begin{pmatrix}17&7&6\\7&17&6\\6&6&18\end{pmatrix}.
$$
Its diagonal, principal minors on pairs $12,13,23$ and determinant are
$$
 (68,68,72,32,36,36,16)/120 .
$$
Write $Q$ for the sum of the three pair readings and $V$ for the triple. The work prediction is $Q_*=13/15$, $V_*=2/15$. For the [centred work ellipsoid](../../../../../../../../../../../../../../tidal_shape/reply_area/three/SURFACE.md#which-comparison-transfers), the summed squared projections onto three orthogonal planes are $\pi^2Q_*$, and its volume is $4\pi\sqrt{V_*}/3$.

## The independent reading at the doors

Before each entry to 7 register the last numbered issues by matching the directed payments in the six books. Mark an arm if either end last paid the other. Call the three mark probabilities $a,b,c$, the joint probabilities on pairs $p,q,r$ in the order above and the triple $V$. Here $Q=p+q+r$. The table shows counts per 120 entries.

| Centre and lag | $a,b,c$ | $p,q,r$ | $V$ | $Q$ |
|---|---|---|---:|---:|
| 0, every lag | 68,68,72 | 32,36,36 | 16 | 104 |
| 33, lag 0 | 54,75,72 | 33,30,39 | 21 | 102 |
| 33, lag 1 | 75,75,72 | 42,39,39 | 18 | 120 |
| 33, lag 2 | 75,54,72 | 21,39,30 | 9 | 90 |

At 2, take the frequencies $C_5,C_{10}$ of pairs of late returns [as defined here](LATE.md#the-two-frequencies). For any entry-invariant mixture put $x=w_0=120C_5$ and $z=w_2=120C_{10}$. Observer 2 can predict the readings at 33 without seeing the leaf books,
$$
 V=\frac{18+3x-9z}{120},\quad Q=\frac{120-18x-30z}{120}.
$$
Another check at 33 needs just the singles on the two leaf arms and the triple,
$$
 Q-Q_*=2(a-b)+8(V-V_*).
$$
These are exact identities from the measured table. A single release stays on a single cycle. Mixtures below are reweightings of the measured periods.

## What fails even with a new ruler

All mixtures with $V=V_*$ have
$$
 w=(1,1,1)/3+t(3,-4,1),\qquad -1/9\le t\le 1/12,
 \qquad Q=Q_*-7t/10.
$$
For instance $(0,7,2)/9$ gives the same work matrix and triple as the equal mixture and $Q=17/18$.

If the seven probabilities were the principal minors of any real Gram matrix, its squared off-diagonal entries would be $ab-p,ac-q,bc-r$. Expanding its determinant and squaring the term containing all three off-diagonals requires
$$
 (V+2abc-ar-bq-cp)^2-4(ab-p)(ac-q)(bc-r)=0 .
$$
Across the full mixture triangle the left side is
$$
 (3x^2 z+4x^2+2x+z^2-z-1)/2500 .
$$
At the matched volume, substitution gives instead
$$
 \frac{(3x-1)(27x^2+138x+95)}{202500}.
$$
Only $x=1/3$ works, hence $t=0$. There the displayed work matrix supplies the fit. The test requires all seven identifications in consistent units. Consequently, among invariant mixtures at this volume, admitting a simultaneous Euclidean fit selects exactly the unique maximum of the list entropy. This is a conditional selection principle. A scalar area alone is weaker. Away from the volume constraint even the full Gram identity admits nearby alternatives. At equal weights the polynomial numerator above has derivatives $16/3,0$ in $x,z$. The implicit function theorem gives a curve with $z$ free. The positive choices of the three off-diagonals continue along it by continuity because their squares, the sign of the determinant cross term and all principal minors are strictly positive there.

## Which entropy changes?

The [missing entropy](FORKS.md#which-entropy-does-this-fix) $\ln3-H(w)$ is zero at the equal mixture and positive elsewhere. The work ruler, hence every fixed function of its lengths and angles, stays constant throughout. At the matched volume the missing entropy is $39t^2+O(t^3)$, whereas the contact pair sum moves linearly in either direction. Thus a positive constant times the change in that sum cannot supply the missing entropy either. The total list entropy already has zero slope at equal weights. Stationarity there with a constant work area leaves the gain undetermined.

A different test uses $H_{33}$, the entropy of 33's last door given its three neighbours' last doors. If $C$ contacts are marked there are $4-C$ available doors, since the neighbours pointing inward exclude distinct choices and 33 marks one more. The log of this count gives
$$
 H_{33}\le \ln3+V\ln(9/8)-Q\ln(3/2).
$$
The equal mixture attains the bound by uniformity on the allowed lists. The slack is nonnegative and differentiable there. Its derivative vanishes, so $H'_{33}(0)=\tfrac7{10}\ln(3/2)$ at fixed volume. The work area has zero derivative. **No gain multiplying this work area gives stationarity for this conditional entropy over the fixed-volume mixtures.** If one also imposes the seven Euclidean identifications there is only a single feasible mixture at this volume, so the slope test no longer applies. A contact score would cancel that slope, but its geometric interpretation fails the determinant test as soon as the odds move.

Run `python3 -IBS sections.py` here. The replay reads three periods in each of eight banks, checks the late pairs against the registered cuts and verifies the polynomial identity at seven rational points for degree at most six. This is a retrospective comparison. No new independent purchases, proper areas, time units or free accelerations are inferred.

## A prediction with one more leaf

Retain 129 on one collector door of 96. Assume separated trips, a legal starting list and the same input at 7. The [tree recursion](../../../../../../../../../../../../../../../openRSI/community/forks/THEOREM.md#counting-on-two-clocks) gives period and return pairs $(8,3)$ at 96, $(55,24)$ at 33, $(368,165)$ at 0 and $(939,368)$ at 7. The child periods are coprime at every fork. One cycle covers all 939 lists. The predicted turn totals in the previous order with 129 appended are $(368,165,55,72,27,24,9)$.

For the 939 cuts the work calculation now uses branch ratios $(1/3,1/3,24/55)$ and $(3/8,1/3,3/7)$ respectively. It predicts these independent contact counts.

| Centre | Singles | Pairs | Triple | Pair sum |
|---|---|---|---:|---:|
| 0 | 533,533,567 | 251,285,285 | 127 | 821 |
| 33 | 549,537,567 | 267,297,285 | 135 | 849 |

To see why, ground all outgoing slots, including the inlet to the tree. The legal last-issue lists orient spanning trees towards ground, with parallel doors distinguished. Let $B$ be an incidence matrix with the ground row deleted. Its columns on the three arms form $E$. By Cauchy–Binet each spanning tree contributes one to $\det(BB^\top)$, since cyclic columns are dependent and a tree determinant is $\pm1$ by deleting leaves. Increasing the three arm weights from 1 to $1+t_i$ multiplies the determinant by
$$
 \det(I+\operatorname{diag}(t_i) E^\top(BB^\top)^{-1}E).
$$
Here $BB^\top=3I-T$. Orient the three arms outwards, so the middle Gram matrix is the work matrix above. Comparing coefficients gives the contact frequencies under the uniform census. The triple frequencies at the two centres now differ. Uniformity on each available list gives the conditional entropy difference $H_{33}-H_0=[8\ln(9/8)-28\ln(3/2)]/939$.

Selecting just one extension per old list instead predicts the old equal-weight table at both centres. This selection changes the registered contact frequencies. It need not change the measured work on the full release. The [four enlarged banks](WINDOW.md#which-conclusion-transfers) confirm every entry in the table and the selected counts $(204,204,216,96,108,108,48)$ at both centres. The eight earlier banks belong to the six-home experiment.
