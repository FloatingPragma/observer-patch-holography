# Can the first field response measure smooth travel time?

**2a · 2b. There is a finite obstruction to one exact reading.**
Even allowing an independent clock offset at every seam, the first
closing changes cannot all be exact shortest travel times between
fixed points of a common smooth stationary optical geometry. The
argument allows curvature and any spatial dimension.

The word **exact** matters. A flat placement in two spatial dimensions
matches the timing constraints used in the contradiction to within
0.081 of one tick. The result leaves an approximate description open.

[Selection](CORNER_PLAN.md) · [Reverse control](REVERSE_PLAN.md)
· [Measured timings](corner.json) · [Delivery to 944](corner_view/receipts.json)
· [Reader](corner.py) · [Finite implication](Corner.lean)
· [Error control](test_corner.py)

## Whose clocks?

On one random L3 opening, take each seam's closing reading at its
two endpoints. In a matched comparison, the source set consists of
**all** seams whose signed transfers first change on the launch write.
Record the first write on which the closing reading at a receiving seam
differs. Subtract the source write label. These differences are protocol
counts. The [first-response result](FRONT.md) separately establishes
the timing of conditional influence in the ideal law. It uses the
measured gain tables, including subsequent changes.

Homes 0, 1279 and 944 agree on each delivered active history. On the
ordinary settlement their seals are 491, 487 and 485. Each active
write advances the reference clock by $\pi/(6\log 3)$. The comparison
of two preparations requires a laboratory outside either individual
journal. No observer sees their difference in one tape.

## Three launches and a fourth prediction

Let $S=\{742,1883\}$ be the initial changes on B's write 16,
$T=\{730,1882\}$ those on B's 110 and $A=\{4\}$ the reply setting
on home 0's 174. These labels name separate matched experiments
against the same ordinary history. Here A denotes a **seam**.
The stations P and R are seams 1439 and 159 at home 944.

| Launch | 742 | 1883 | 730 | 1882 | A | P | R |
|---|---:|---:|---:|---:|---:|---:|---:|
| S | 0 | 0 | 2 | 1 | 14 | 6 | 7 |
| T | 2 | 1 | 0 | 0 | 14 | 6 | 7 |
| A | 14 | 14 | 14 | 14 | 0 | 20 | 21 |

All 21 first unequal closing labels in the delivered floating-point
records agree here with the analytic support calculation. Several
amplitudes are below independent detector resolution. Counting
all 1,920 seams, 88 have A delay exactly 14 more than both S and T
delays. We selected P from these by the [fixed rule](CORNER_PLAN.md).

* **Extension.** On write 2 the last slot between 944 and 947
  has an odd moving split. Reversing their offer pair changes one
  signed transfer on that write, at P. The closing difference is
  −1 there, zero at R. On write 3 the R difference is +0.107242.
  The sphere settles at 694, and 944 seals at 736. The intervention
  identifies a P-to-R delay of one in this comparison.
* **Coincidence control.** Reverse the offer pair on write 3 at
  R (900 and 944). The changed transfers on 3 are at 156 and R.
  The closing difference at R is −1. At P it is still zero.
  In particular it did not change on write 2. The sphere settles
  at 416, and 944 seals at 458. Only the lower bound of zero
  for R-to-P is needed. An additional source cannot make a
  minimum arrival later.

Both cases include the pinned Collider and a second full legal
execution, with 183 strict repairs. The [reader](corner.py) checks
the first three recorded writes against the exact winners, the paired
priority inequalities at the identity, and interval enclosures for
the R readings. For the forward setting the nonidentity witness at
R is +0.110578 on write 3. The reverse setting has a changed current
at R. Prefix equality before either intervention follows directly
from the rule. Values at the identity are mathematical witnesses,
separate from the measured differences.

## What the exact interpretation would imply

Grant one common clock unit and write the time of label $n$ at
station $i$ as $n+h_i$. Allow every $h_i$ to vary independently.
Place the stations at fixed interior points of a common smooth
Riemannian optical manifold with minimizing paths between them.
For travel at unit optical speed put

$$
 D(i,j)=d(i,j)+h_i-h_j,\qquad C(J,j)=\min_{i\in J} D(i,j).
$$

Identify the counts in the table with $C$, using the initial set
only, no additional response time and no label rounding. This also
requires the same placement and calibration across the experiments.
These are additional physical assumptions. No claim about causality
in the full repair follows from a meter reading alone.

1. Since $D(P,R)=1$ and $D(R,P)\ge0$, symmetry gives
   $2d(P,R)\ge1$. Coincident locations with different offsets
   cannot explain this step.
2. Pick $s\in S$ and $t\in T$ realizing the two minima at P.
   Then $D(A,s)+D(s,P)=14+6=D(A,P)$ and likewise through $t$.
   Offsets telescope, so both concatenations attain the shortest
   distance to P.
3. Both extend along the **same** minimizing P-to-R segment,
   because $20+1=21$. Both extended curves minimize length.
   A minimizing curve in a smooth interior cannot turn a corner.
   At P both have the same outgoing unit tangent along a nonzero
   segment. Uniqueness of the geodesic equation backwards makes
   the two prefixes coincide up to arclength parametrization.
   This avoids assuming unique paths to a cut point.
4. If $s$ precedes $t$ on that prefix, additivity gives
   $D(s,t)=D(A,t)-D(A,s)=0$. The table requires every such
   delay to be at least 1. The other order fails by the same
   calculation. Coincidence along the prefix fails too.

[Lean](Corner.lean) verifies the arithmetic **conditional on** the
geometric extension property in step 3. The smooth geometry argument,
the detector calculation and the archive checks have separate proofs.

## How much does this constrain an effective continuum?

Place A, P and R at $(0,0),(20,0),(21,0)$. Put S at
$(14,-1.5),(14,-0.5)$ and T at $(14,1.5),(14,0.5)$ in table order.
Set all offsets to zero. The largest discrepancy in the 21 entries
is $\sqrt{14^2+1.5^2}-14<0.081$. The P-to-R distance is one.
The reverse lower bound also holds. This is a seven-site control,
chosen after inspecting the table. It does not estimate the optimal
error or fit all 1,920 stations.

The native ring graph allows joining routes. Equating each first
response to an exact continuum ray would reject smooth optics even
when an error well below one recorded tick removes this contradiction.
For physical reconstruction the next question is which timing law
predicts **resolvable readings** on withheld settings, including
freely moving matter and a calibrated clock comparison. The result
does not force a varying metric, an expansion history or gravity.
