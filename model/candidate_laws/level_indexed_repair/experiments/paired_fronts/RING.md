# What the 61 receivers can date together

A Level 4 panel of **level-indexed repair v0.1** predicted 44,494 payment paths and 50,308 absences outside the comparisons forced by local order and the calibration paths and absences. Every prediction held. A simpler rule using six directions also predicts every answer. The records distinguish some clock hypotheses and leave the physical unit, the meaning of a missed signal and the geometry open. The final law remains open.

## 1 · Settlement and 2a · What the receivers compare

The [plan](RING_PLAN.md) preceded the Level 4 run. Station 612 is the centre of the [mounted panel](mount.py). Start with four units per working station, placement one, seed 60919 and ordinary priority. Only 76, 948 and 1572 carry opening tags. Let the whole sphere settle. The two traversals gave the same fingerprint.

* Settlement SHA-256 `cf566f2dce2c3aa5ca559305924ea397667f509e04805737e9b413aed6886f69`
* [Saved books](ring-4.json.gz) SHA-256 `4e6d4e8239832fb9505ad7ef2ca1a45b790139e02f26cd9445742e2a5a18d034`

Use the opening and every third receipt as local marks 0 through 14. For each of the first two tags, subtract the centre's first reporting group from the receiver's. The two differences label the receiver by \(p=(x,y)\). All 61 labels occur once in
\[
 h(p)=\max(|x|,|y|,|x+y|)\le4.
\]
The third tag arrived in group \(8-x-y\) at all 61. The labels select pairs for comparison. No contact length or time of service enters the reconstruction.

A path follows local order and [matched payments](paths.py). Compare sender, recipient, ordinal on that route and payload. The saved first 120 entries per working book, or the end of that book, suffice to trace all incoming dependencies of the tested marks. A missing payment path says how this traffic travelled. Interpreting it as a limit on the time available for any signal is an extra assumption.

[Seven receivers](OPTICAL.md) test the effect of spatial curvature and expansion. They also show what a second clock interval could distinguish.

## 2b · A static description with free clock readings

Give each receiver \(u\) a fixed point \(X_u\) in a Euclidean space of any dimension. Let \(d_{uv}=|X_v-X_u|\). Give it strictly increasing dates \(t_{u,k}\), with no common origin, steady rate or synchrony imposed. Choose units with signal speed one. For a comparison from \(u,k\) to \(v,l\) impose
\[
 t_{v,l}-t_{u,k}\ \begin{cases}
 \ge d_{uv}&\text{for a path},\\
 \le q d_{uv}&\text{for an absence}.
 \end{cases}
\]
Minimize \(q\ge1\). The choice of this criterion and both closed inequalities belong to the reconstruction. A delay in making a payment could account for an absence even inside a physical light cone.

For label differences write \(s=\Delta x^2+\Delta x\Delta y+\Delta y^2\). Use only these two lists, in both directions at every available start.

* **1,904 paths** in one step between pairs with \(s=1\) along a row of fixed \(y\) or with both ends on \(h=4\).
* **240 absences** in seven steps between pairs with \(s=48\).

**Result.** The minimum is \(7/\sqrt{48}\), about 1.01036. At the minimum the points lie in a plane. After one choice of unit and origin, all squared distances equal \(s\) and 775 of the 915 dates must equal their local indices. The [plan](RING_PLAN.md) used a conservative 759. We keep its forecast unchanged and account for the extra 16 below. Even arbitrary changes in local clock rates cannot give \(q=1\) in this static model.

### Why the bound holds

Number the six corners cyclically from \((-4,0)\) through \((-4,4),(0,4),(4,0),(4,-4),(0,-4)\). Write \(\ell_i\) for the distance from corner \(i\) to \(i+1\), \(m_i=\max(\ell_{i-1},\ell_i)\) and \(D_i\) for its distance to \(j=i+2\).

Four one-step paths reach either neighbour. Returning gives \(t_{i,k+8}-t_{i,k}\ge2m_i\). For \(z_k=t_{i,k}+t_{j,k}\), this and the two seven-step absences give
\[
 z_{k+8}-z_k\ge2(m_i+m_j)\quad(0\le k\le6),\qquad
 z_{k+7}-z_k\le2qD_i\quad(0\le k\le7).
\]
Each list sums on the left to \(\sum_{k=8}^{14} z_k-\sum_{k=0}^6 z_k\). Thus \(qD_i\ge7(m_i+m_j)/8\). The unequal spans eliminate every interior clock reading.

Two inequalities finish the argument. All sums below run over the six corners.
\[
 \sum (m_i+m_{i+2})^2\ge4\sum\ell_i^2,\qquad
 \sum D_i^2\le3\sum\ell_i^2.
\]
For the first, subtract \(\sum(m_i-m_{i+2})^2\) from \(4\sum m_i^2\). The subtracted sum is at most \(\sum |m_i^2-m_{i+2}^2|\le2\sum |m_i^2-m_{i+1}^2|\). This leaves at least \(4\sum\min(m_i,m_{i+1})^2\), which suffices. For the second, the six directed edges \(e_i\) sum to zero. On each nonconstant Fourier mode \(k=1,\ldots,5\), adding a sequence to its cyclic shift multiplies its squared norm by \(4\cos^2(\pi k/6)\le3\). Apply this to each component, since \(D_i=|e_i+e_{i+1}|\). The edges cannot all vanish since the seven-step bounds would contradict increasing dates. Combining the inequalities gives \(q\ge7/(4\sqrt3)\).

The bound is attained. The books give a path exactly when \(l-k\ge h(p_v-p_u)\) for the tested nondecreasing indices. Take \(X=(x+y/2,\sqrt3 y/2)\) and \(t_{u,k}=k\). For differences, \(3h^2/4\le s\le h^2\), as follows by holding the largest of the three absolute coordinates fixed. A path has \(l-k\ge\sqrt s\). An absence has \(l-k\le h-1\le7h/8\le(7/\sqrt{48})\sqrt s\) since \(h\le8\). This verifies the fit even on the full table.

### Why all minimizers agree

Equality in the polygon bound leaves only
\(e_i=A\cos(\pi i/3)+B\sin(\pi i/3)\).
No \(m_i\) vanishes, since two consecutive zero edges would kill both coefficients. For positive \(m_i\), equality in the scalar bound first forces \(m_i=m_{i+2}\), then \(m_i=m_{i+1}\) and finally equal edge lengths. Substituting \(i=0,1,2\) gives \(A\perp B\) and \(|A|=|B|\). The corners form a regular hexagon. Set its side to four.

Every bound in the two lists must be tight, including each direction of each absence. Hence
\[
 t_{i,k+8}=t_{i,k}+8,\qquad t_{i+2,k+7}=t_{i,k}+7.
\]
At each start the two other corners of an alternating triple have the same date since they share a target. This also fixes equality within each triple at the ends. Subtract the seven-step rule from the eight-step rule to obtain unit gaps through mark seven, then transport them by seven steps. Four-step paths both ways between neighbours force equal origins for the two triples. Set that origin to zero.

Each four-link side path has elapsed time equal to its end distance. Every intermediate point lies on that straight segment and each link uses exactly its distance in time. At the \(j\)-th point along a chain of length \(b=4\), let \(u\) be its distance from the first end. Reach mark seven from opposite ends starting at marks \(7-j\) and \(7-(b-j)\). Equality gives
\[
 7-j+u=7-(b-j)+b-u,
\]
so \(u=j\) and the date is seven.

Every boundary point has a partner with \(s=48\). Against its partner's mark seven the absences bound its date zero from below and date 14 from above. Seven-link walks on the boundary to and from fixed marks seven supply the reverse bounds. Every intervening boundary mark lies on a walk of 14 unit links between fixed endpoints, so its date is fixed too.

Each row of constant \(y\) spans \(b=8-|y|\) links between fixed boundary points at distance \(b\). The same two walks through mark seven give the position of every interior point. For an interior point let \(n\) be the number of row steps to the nearer end. Walking in from that end and back fixes every mark \(n\le k\le14-n\). On the boundary take \(n=0\). The plan counted only row walks, omitting 16 dates on the two horizontal boundary sides. With all measured unit links the nearest boundary is \(n=4-h(p)\) steps away and the count rises to 787.

These counts are sharp. Move all dates earlier than the fixed interval back by a common small positive amount, and all later dates forward by that amount. This preserves order. The distance \(n\) to the boundary changes by at most one across a fitted unit link, so its time difference cannot decrease. In the full table every tight longer positive path splits into unit steps along a lattice direction since \(s=h^2\) there. The only tight absences between distinct points satisfy \(48(l-k)^2=49s\), hence \(l-k=7,s=48\) since \(s\le64\). Their endpoints lie on the boundary. All other inequalities have room for a sufficiently small change. The [independent count](ring_dates.py) propagates the tight date inequalities in both directions from one corner.

### How much motion could matter?

One consequence survives when receivers move. Suppose a flat chart satisfies both comparison rules with \(q=1\). If the six corners have speeds bounded by \(v\) in that frame, then
\[
 v\ \ge\ \frac{1-4\sqrt3/7}{2+2\sqrt6}\ >\ 0.00148
\]
in signal speed units. This is a necessary condition under the assumed signal interpretation. It measures no speed in the books.

To see this, take the position of each corner at the midpoint of its own coordinate interval \(T_i=t_{i,14}-t_{i,0}\). Each of its recorded positions lies within \(a_i=vT_i/2\) of this point. Let \(L_i,D_i\) be the distances between these reference points at separations one and two on the ring. In the previous argument replace each side by \(\ell_i=\max(0,L_i-a_i-a_{i+1})\) and each upper bound by \(B_i=D_i+a_i+a_{i+2}\). The triangle inequality justifies both replacements for every launch, including a moving return. The sums and the scalar inequality give \(\|\ell\|\le4\|B\|/7\) in the Euclidean norm on six entries.

Add the missing-path bounds in both directions for starts zero and seven. Then \(T_i+T_{i+2}\le4B_i\). Put \(b_i=a_i+a_{i+2}\), \(c_i=a_i+a_{i+1}\). Thus \(\|b\|\le2v\|B\|\) and \(\|c\|\le2\|a\|\le\sqrt2\|b\|\) by nonnegativity. The polygon bound gives
\[
 0<\|B\|\le\sqrt3\|L\|+\|b\|
 \le\sqrt3(\|\ell\|+\|c\|)+\|b\|.
\]
Substitution yields the stated lower bound. If a missing payment can conceal a signal, that upper bound on the time difference is unavailable.

## 2b · Which predictions could have failed?

For index gap \(k\), predict absence for \(k^2<s\) and a path for \(48k^2>49s\). Use only the original 759 dates. Remove answers forced by the calibration comparisons and local orders. A positive implication requires a walk of at most \(k\) fitted unit links. A negative implication occurs if adding the proposed path completes a forbidden connection. For a proposed path from mark \(i\) to \(j\), let \(a,b\) be shortest fitted walk lengths leading in from a forbidden start station and out to its end station. A forbidden start mark exists precisely when
\[
 \max(0,j+b-7)\le\min(i-a,7).
\]

| Distinct receivers, nondecreasing marks | Comparisons |
| --- | ---: |
| Calibration | 2,144 |
| Outside the enrolled dates | 135,126 |
| Between or on the two bounds | 9,188 |
| Forced by the calibration order outside that band | 197,940 |
| Predicted paths, all present | 44,494 |
| Predicted absences, all absent | 50,308 |
| Total | 439,200 |

These are overlapping comparisons on one settlement. The third-tag test, the count of predictions and the reconstructed clock share records. The same counts hold retrospectively on the [two Level 3 priorities and bounded Level 202](MOVING.md). The earlier stock-two control fails to supply the labels. The six-direction rule \(k\ge h(p_v-p_u)\) reproduces the full table without clock fitting. It remains a competing explanation. A physical clock test needs a second process whose readings at shared events can distinguish the reconstructions. The [flash test](TRIANGLE.md) treats reporting delay separately.

Run `python -IB ring_acquire.py` here to regenerate the complete Level 4 settlement twice and compare the saved prefixes. Run `python -IBS ring.py` and `python -IBS ring_dates.py` for the table and date checks.
