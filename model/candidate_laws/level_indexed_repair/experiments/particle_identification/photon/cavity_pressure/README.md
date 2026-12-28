# Three encounters with a wall and one capture

On prepared complete Level 202, observer 2035 receives the same freely travelling surplus three times. Its last visit leads to a single absorption at 160 from 417. The entries at both ends of every payment reconstruct each flight in order. If each source preserves its momentum magnitude through the three encounters, six independent squared-impulse readings could give the momentum of each source without knowing the angles between the wall’s sides. Each source uses the same first link in its two settings. Four readings suffice when the three sources are independently known to match.

### What the wall and catcher record

Call the three neighbours of wall 2035 sides 0, 1 and 2, in the order 2044, 2038, 1940. In asymmetric exposure $i$, the single surplus starts at neighbour $i$, hits the wall twice from $i$ and once from $i+1$ modulo three. On its first visit it returns directly to its payer. In each balanced exposure the wall is hit once from each side. In all six exposures the wall pays once through each side. No grant, mark or routing instruction is applied during any flight. Ready sides are set before release, with one resident at each working register except the prepared vacancies at 160 and 162. The exterior remains quiet. All paid paths lie inside the two physical collars, which yield identical books. The itinerary and work tests use payment credits as local event labels.

| Initial neighbour | Asymmetric contacts through absorption | Balanced contacts through absorption | Wall counts by side, incoming plus outgoing, asymmetric |
| --- | ---: | ---: | --- |
| 2044 | 24 | 24 | 3, 2, 1 |
| 2038 | 24 | 18 | 1, 3, 2 |
| 1940 | 22 | 20 | 2, 1, 3 |

After the flight, a task from 167 to 162 costs one grant at 160 in every setting. It costs two with the source disabled. Observer 162 receives the separate closing payment from 185 in both cases. Each flight therefore delivers one unit on the independently exercised [substitution standard](../angular_aperture/work/README.md).

Separate copies at each cut let the wall’s neighbours challenge its response. Immediately after each of its three scientific payouts, and after capture, the wall pays nothing on three unfunded attempts. One grant at a time then buys three successive payments whose recipients identify its ready side. That side moves one and two places after payouts one and two. After payout three the new paired task tickets exactly match those from the unhit control. One extra local deposit gives one additional payout on the same instrument. The wall retains the earlier impact records. Its restored work and ready side exclude this particular readout as a retained force impulse.

### What an independent impulse meter could establish

Let $u_j$ be fixed outward unit bearings at the wall in a common inertial laboratory. Incoming momentum on side $j$ must have the reciprocal direction. Require the same magnitude $p$ on all incoming and outgoing legs and across the enrolled releases. Momentum conservation then calls for a total impulse to the wall and its support of $I=-p\sum_j w_j u_j$, where $w_j$ are the measured incoming-plus-outgoing counts. This is the impulse accumulated at the three encounters, after accounting for other forces on the apparatus. A recoiling or driven guide that changes the flight momentum requires independent calibration of those changes.

Write $I_i$ for the three asymmetric settings, $I_*$ for any balanced setting and $s=u_0+u_1+u_2$. The measured three asymmetric count vectors have Gram matrix with diagonal 14 and off-diagonal 11. Consequently

$$
\sum_i |I_i|^2=p^2(9+11|s|^2),\qquad |I_*|^2=4p^2|s|^2,
\qquad
p^2=\frac{\sum_i |I_i|^2-(11/4)|I_*|^2}{9}.
$$

At least one asymmetric setting requires $|I_i|\ge\sqrt{3}\,p$. Three bearings spaced by 120° realize equality. The balanced impulse may vanish. A calibrated instrument giving errors at most $e_i,e_*$ in the **squared** impulse readings would determine $p^2$ to within $(\sum_i e_i+11e_*/4)/9$, in addition to any departure from the common-momentum or reciprocal-bearing assumptions.

### Comparing three sources of potentially different momenta

For the two settings of each emitter $i$, let $A_i,B_i$ be the squared impulses on the wall in the asymmetric and balanced settings respectively. Allow distinct $p_i>0$ across emitters. Require the same $p_i$ in its own two settings and throughout both flights. The two settings share the physical first payment from the selected neighbour to 2035 and the final payment $417\to160$. Write $G_i=|\sum_j w_{ij}u_j|^2$ for the asymmetric geometric factor. Then $A_i=p_i^2G_i$ and $B_i=4p_i^2|s|^2$. Because $\sum_i G_i=9+11|s|^2$, when the balanced readings are positive,

$$
p_i^2=\frac{B_i}{9}\left(\sum_j\frac{A_j}{B_j}-\frac{11}{4}\right).
$$

If all balanced impulses vanish exactly, $s=0$. Three unit bearings summing to zero have pairwise dot products $-1/2$, giving $G_i=3$ and $p_i^2=A_i/3$. A mixture of exactly zero and positive balanced readings would contradict the premises for positive $p_i$. Small balanced readings require enough precision to resolve the denominators, or independent evidence of exact closure for the zero branch.

To measure invariant mass, measure the energy of the same signal at capture in a standard calibrated against the impulse meter. Account for any work done or energy lost between the wall and catcher. Then compare $E_i^2-p_i^2$ with zero for $c=1$ under the relativistic dispersion relation. The same equations apply to **mean squared** impulses, momenta and energies within each source ensemble when the two settings sample the same momentum distribution and each pulse maintains its magnitude through its encounters. An exact zero mean mass squared forces zero for every positive-weight class under nonnegative mass squared. The archive measures the common first and last payments, the three wall contacts and a unit of substitutable catcher work. The independent momentum and energy readings remain open.

Read the [protocol](PLAN.md) and [paired notebooks](books.json.gz). Run `python3 -IBS read.py` for standard-library verification or `python3 -IB acquire.py` to reacquire from the native law on collars 15 and 16.
