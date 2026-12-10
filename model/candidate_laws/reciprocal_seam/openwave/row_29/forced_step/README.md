# Row 29 · The two-stage steps that keep Gauss, rest and face locality

Take every linear two-stage update of seam readings $E$ and face readings $B$: first $B' = B - NE$, then $E' = E + MB'$. On a chart where the boundary of every face holds exactly one cycle, Gauss at gain one with face locality forces the seam write $M = C\Lambda$, and resting charges at rest with face locality force the face read $N = VC^{\top}$, with free diagonal matrices $\Lambda$ and $V$. The seam readings then obey $E_{t+1} - 2E_t + E_{t-1} = -CKC^{\top}E_t$ with one weight $K_f = \lambda_f\nu_f$ per face.

Exact elimination finds both solution spaces of dimension equal to the number of faces on the fully enrolled and the registered sphere of Levels 1 to 4, on sixteen further Level 1 seeds and on the Level 202 camera of the row 29 record. The registered step lies in both. The three camera receivers separate a changed law that breaks either requirement from the registered step within two ticks: the changed face read at the first tick, and the changed seam write at the second tick on receiver 19.

**Audit.** An [independent audit of 10 December 2026](../../AUDIT_20261210.md#audit-of-the-row-29-step-record) confirms the mathematics and the receipt and reads the result as a count inside a declared class. It is no forcing of the field step from independent requirements, and neither the grade of row 29 nor its expected mark changes. Three findings decide this. The requirement that resting charges stay at rest is no observation of the law: no registered operation relaxes a field to its potential field, and the requirement restates the face read through its kernel. The two-stage class carries the wave: the one-stage update $E' = E - \tfrac{1}{9}CC^{\top}E$ keeps every Gauss sum, fixes every resting field, is face-local and decays. The zero step and negative weights meet all three requirements, so waves and their speed rest on the declared positive weights and the calendar. The Lean lemmas prove the statement for one cycle in local form; charts, bridges and several cycles are prose and finite checks. The earlier [classification of the local quadratic action](../../../../../../code/maxwell_local_selection/PROOF.md) holds the same selection with the same limit.

The weights $K_f$, the time unit, the faces of the chart and the class of steps stay declared. Reversibility selects nothing in this class. [Record](forced-step.json) · [Program](forced_step.py) · [Tests](test_forced_step.py) · [Lean lemmas for one cycle](CycleCirculation.lean)

## Statement

**Chart.** A face chart has owners, oriented seams and faces. A seam joins two different owners and is stored in one direction. $E_s$ is the signed reading on seam $s$ and $B_f$ the reading on face $f$. The matrix $D$, owners by seams, has $D_{as} = 1$ where seam $s$ leaves owner $a$, $-1$ where it enters and $0$ elsewhere. $(DE)_a$ is the outward sum that owner $a$ compares with its charge. The boundary $\partial f$ is the set of seams on the boundary walk of face $f$, and $H_f$ is the graph of those seams and their end owners. The matrix $C$, seams by faces, counts the signed passes of the walk of $f$ along $s$: $1$ along the stored direction, $-1$ against it, $0$ for a seam off the boundary and for a bridge, which the walk passes once each way. Every column of $C$ is a closed walk, so $DC = 0$.

**Class of steps.** A step is a pair of real matrices, $N$ faces by seams and $M$ seams by faces, applied as $B' = B - NE$ and then $E' = E + MB'$. The registered step is $N = \mathrm{diag}(h/A_f)C^{\top}$ and $M = hC$ with $h = 1/3$ and $A_f$ one sixth of the corner count of the face. [Electric seams](../../../SPEC.md#electric-seams)

**Requirements.**

- **(G) Gauss at gain one.** $DM = 0$. The step changes no owner's outward sum, in every state.
- **(L) Face locality.** $M_{sf} = 0$ and $N_{fs} = 0$ unless $s \in \partial f$.
- **(S) Resting charges stay at rest.** $ND^{\top} = 0$. A state with $B = 0$ and the potential field $E = D^{\top}\varphi$ of any owner potential $\varphi$ is a fixed point.

**Theorem.** Write $k_f$ for the cycle rank of $H_f$: its seams, minus its owners, plus its connected components.

1. $M$ meets (G) and (L) exactly when every column of $M$ is a circulation of its face's boundary graph. $N$ meets (S) and (L) exactly when every row of $N$ is such a circulation. Hence $N$ solves (S) with (L) exactly when $N^{\top}$ solves (G) with (L), and each solution space has dimension $\sum_f k_f$.
2. Every entry on a bridge of $H_f$ is zero. A bridge adds a constraint and no freedom.
3. **One cycle.** If $k_f = 1$ and the column $Ce_f$ is nonzero, the circulations of $H_f$ are the multiples of $Ce_f$. On a chart where this holds for every face, $M = C\Lambda$ and $N = VC^{\top}$ with $\Lambda = \mathrm{diag}(\lambda_f)$ and $V = \mathrm{diag}(\nu_f)$, and each solution space has one dimension per face. A simple cycle is the case without bridges.
4. **Several cycles.** If $k_f \ge 2$, the column and the row of $f$ each hold $k_f - 1$ further dimensions. On a connected chart drawn on a sphere every block of $H_f$ is a bridge or a simple cycle, and the freedom is one weight per cycle: $Me_f = \sum_j \lambda_{f,j} z_{f,j}$ over the cycles $z_{f,j}$ of the boundary, each signed as the walk of $f$ runs it, where $Ce_f = \sum_j z_{f,j}$ takes all weights equal.
5. **Recurrence.** Every step of the class gives $E_{t+1} - 2E_t + E_{t-1} = -MNE_t$. Under 3 the right side is $-CKC^{\top}E_t$ with $K = \Lambda V$. In general it is $-\sum_f m_f n_f^{\top} E_t$ with $m_f$ and $n_f$ circulations of $H_f$.

Two cycles of one boundary that share an owner need four seams at that owner. With three gateways at every owner a face with several cycles has them joined by a path of bridges, so a part of the enrolled network with a cycle of its own hangs on the rest by a bridge.

## Proof

**1.** By (L) the column $Me_f$ lives on $\partial f$. The entry $(DM)_{af} = \sum_s D_{as}M_{sf}$ is the outward sum of that column at owner $a$, read as a flow on $H_f$. An owner off $H_f$ gives an empty sum. So (G) says that each column is conserved at every owner of its boundary graph, which defines a circulation. The columns of different faces are separate unknowns, so the solutions are the direct sum of the circulation spaces. The entry $(ND^{\top})_{fa} = \sum_s N_{fs}D_{as}$ is the same sum for the row of $f$. The incidence matrix of a graph with $c$ components has rank owners minus $c$, because a potential is annihilated exactly when it is constant on each component. The circulations of $H_f$ therefore have dimension $k_f$.

**2.** Removing a bridge $s$ splits its component of $H_f$ in two. Add the conservation equations of all owners on one side. Every other seam of that side enters once with each sign and cancels, which leaves $x_s = 0$.

**3.** The column $Ce_f$ lives on $\partial f$ and $DC = 0$, so it is a circulation of $H_f$. A nonzero vector spans a space of dimension one. The direct argument for a simple cycle: every owner on the cycle meets exactly two seams $s$ and $s'$ of the face, and its equation reads $\sigma_{s'}x_{s'} - \sigma_s x_s = 0$, where $\sigma = \pm 1$ marks the stored direction relative to one direction of travel. The product $\sigma_s x_s$ is one number $\lambda$ on the whole cycle, so $x = \lambda\sigma$. The Lean file proves this for a cycle of any length, once for the column and once for the row.

**4.** Let the chart be a connected graph drawn on a sphere. A seam with one face on both sides is a bridge of the chart and hence of $H_f$. A seam of $\partial f$ with two different faces on its sides lies in a two-connected block $Q$ of the chart. The face of $Q$ that contains $f$ is bounded by one simple cycle $Z$. Every other part of the chart drawn inside that face of $Q$ meets $Q$ at a single owner, so the region along $Z$ is one face of the chart. That face is $f$, and the seams of $Q$ on $\partial f$ are exactly those of $Z$. Two blocks of the chart share at most one owner. So every block of $H_f$ is a bridge or one such cycle, the cycles share no seam, and their signed indicators form a basis of the circulations. The walk of $f$ runs once around each of them. The finite check computes the blocks of every boundary graph and confirms this structure without using the argument.

**5.** $E_{t+1} - E_t = MB_{t+1}$ and $B_{t+1} - B_t = -NE_t$. Subtract the first relation at $t$ from the same relation at $t+1$.

### The freedom that remains

Under 3 the step holds two numbers per face. The rescaling $B_f \to c_f B_f$ sends $(\lambda_f, \nu_f)$ to $(\lambda_f/c_f, c_f\nu_f)$ and keeps $K_f$. After a release with $B = 0$ the first tick gives $E_1 = (I - CKC^{\top})E_0$, and the recurrence fixes every later seam reading from $K$ alone. One number per face reaches the seam readings. The registered step sets $K_f = h^2/A_f$.

**Reversibility fixes nothing.** Every step of the class is a bijection for every $M$ and $N$: $E = E' - MB'$ and then $B = B' + NE$. The recurrence is unchanged under exchange of $E_{t+1}$ and $E_{t-1}$. Gauss, reversibility and face locality together force the seam write and leave the face read free on all local entries, 1,128 on the camera. The face read is forced by (S).

**A conserved form gives inequalities.** For $\nu_f \ne 0$ every step with $M = C\Lambda$ and $N = VC^{\top}$ conserves

$$Q = E^{\top}E + \sum_f \frac{\lambda_f}{\nu_f} B_f^2 - \sum_f \lambda_f B_f (C^{\top}E)_f .$$

$Q$ is positive definite exactly when every $K_f > 0$ and the largest eigenvalue of $K^{1/2}C^{\top}CK^{1/2}$ is below 4. Every history of seam readings stays bounded only if the eigenvalues of $CKC^{\top}$ lie in $[0, 4]$. Each condition bounds the weights and fixes no value.

**Symmetry.** A symmetry of the chart that carries faces to faces and commutes with the step gives equal $K_f$ on each orbit of faces. No symmetry is among the three requirements.

**The seam weights inside (S).** Requirement (S) names the fields $D^{\top}\varphi$, which gives every seam unit weight. If the resting fields are $W^{-1}D^{\top}\varphi$ for a positive diagonal $W$, the same argument forces $N = VC^{\top}W$. The changed law `weighted_face_read` below is a member of that family.

## Finite check

The unknowns are the entries of $M$, or of $N$, on pairs of a face and a seam of its boundary. The equations are $DM = 0$, or $ND^{\top} = 0$, one per face and owner of its boundary graph. The dimension is the count of unknowns minus the exact rank, by fraction-free integer elimination. Both dimensions agree on every chart, as statement 1 requires. The two linear systems are one matrix, so this agreement cannot fail and checks no more than the count itself.

| Chart | Owners | Seams | Faces | Bridges | Faces with one simple cycle | One cycle with bridges | Several cycles | Dimension of (G) with (L) | Dimension of (S) with (L) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Level 1, every gateway enrolled | 80 | 120 | 42 | 0 | 42 | 0 | 0 | 42 | 42 |
| Level 1, seed 2026120113 | 80 | 105 | 27 | 4 | 25 | 2 | 0 | 27 | 27 |
| Level 2, every gateway enrolled | 320 | 480 | 162 | 0 | 162 | 0 | 0 | 162 | 162 |
| Level 2, seed 2026120113 | 317 | 409 | 94 | 26 | 81 | 13 | 0 | 94 | 94 |
| Level 3, every gateway enrolled | 1,280 | 1,920 | 642 | 0 | 642 | 0 | 0 | 642 | 642 |
| Level 3, seed 2026120113 | 1,278 | 1,671 | 395 | 76 | 356 | 39 | 0 | 395 | 395 |
| Level 4, every gateway enrolled | 5,120 | 7,680 | 2,562 | 0 | 2,562 | 0 | 0 | 2,562 | 2,562 |
| Level 4, seed 2026120113 | 5,113 | 6,789 | 1,678 | 263 | 1,540 | 138 | 0 | 1,678 | 1,678 |
| Level 1, sixteen seeds 2026120800 to 2026120815 | 78 to 80 | 101 to 111 | 23 to 34 | 0 to 6 | 421 in all | 34 in all | 0 | the faces, on each | the faces, on each |
| Level 202 camera of the row 29 record | 896 | 1,148 | 188 | 0 | 188 | 0 | 0 | 188 | 188 |
| Control: Level 1 with a supplied enrollment that leaves one hexagon ring on a bridge | 80 | 115 | 37 | 1 | 36 | 0 | 1 | 38 | 38 |
| Control: two triangles that share one owner | 5 | 6 | 3 | 0 | 2 | 0 | 1 | 4 | 4 |

The sphere charts are the declared chart of observer 0: its enrolled component, its enrolled gateways as seams, and the native faces joined across every gateway that carries no seam. The camera chart holds the 188 enrolled six-seam faces with unit areas; 296 of its seams border no enrolled face and carry no entry of either matrix.

- **None of the 25 charts built from the law has a face with several cycles.** Of their 6,245 faces, 6,019 have a simple cycle as boundary and 226 have one cycle with bridges attached. Each of the 423 bridges forces one entry of each table to zero, and the dimension stays at the number of faces. The hypothesis of statement 3 holds on all 25 charts. Whether a settled enrollment of another seed or level can hold a face with several cycles is outside this check.
- **The two control charts show the extra freedom.** Both are supplied for this check. An enrollment written for it gives one Level 1 face the cycles of 16 and 6 seams joined by a bridge. The two triangles give the outer face two cycles of 3 seams that share an owner with four seams. Each chart adds one dimension to both spaces. On each, a step that reads and writes the first cycle with weight 2 and the second with weight 1 keeps (G), (L) and (S) and is no multiple of the curl.
- **The registered step lies in the solution space on every chart.** $DC$ has no nonzero entry, and $DM$, $ND^{\top}$ and the entries off the boundaries count zero failures.
- **Checks that can fail.** For every face the nullity of its own equations equals its cycle rank and its count of cyclic blocks. Every block of every boundary graph is a bridge or a simple cycle. Every column of $C$ is $\pm 1$ exactly on the cycles of its face. Every sphere chart has Euler characteristic 2. The eight Level 1 to 4 charts have the owners, seams, faces and bridges of the Collider's chart of observer 0, which settles the enrollment with its own engine. The tests repeat the rank with a second exact method on the registered Level 1 chart and both controls, compute the null space face by face on Level 1, plant a sign error in the curl and compare the step with the two existing implementations of the face step. [Collider sphere-field study](https://github.com/muellerberndt/large-defect-collider/blob/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_field/NOTES.md)

## Changed laws that the receivers separate

Every changed law keeps the chart, the areas, the step $h$ and the two-stage form and changes one table, or the step $h$ in both tables for `other_time_unit`. The counts are failures on the camera chart: nonzero entries of $DM$ for (G), entries off the boundary for (L), nonzero entries of $ND^{\top}$ for (S). $W$ is the diagonal matrix that gives each seam half the summed area of the faces on its sides, and $\lvert C\rvert$ is the unsigned incidence.

| Law | Changed table | (G) | (L) | (S) |
| --- | --- | ---: | ---: | ---: |
| `registered` | none | 0 | 0 | 0 |
| `unsigned_face_read` | $N = \mathrm{diag}(h/A_f)\lvert C\rvert^{\top}$ | 0 | 0 | 752 |
| `weighted_face_read` | $N = \mathrm{diag}(h/A_f)C^{\top}W$ | 0 | 0 | 498 |
| `unsigned_seam_write` | $M = h\lvert C\rvert$ | 752 | 0 | 0 |
| `weighted_seam_write` | $M = hWC$ | 498 | 0 | 0 |
| `wider_seam_write` | $M = (h/9)CC^{\top}C$ | 0 | 2,154 | 0 |
| `other_time_unit` | $h = 1/4$ in both tables | 0 | 0 | 0 |

The receivers are those of the row 29 record: the private seams of camera faces 19, 30 and 86. A receiver reads its seam, and each owner compares its outward sum with the value at release. Readings are in thirds of $e$ over 16 ticks, one tick per application of the step. Each state is supplied at release with $B = 0$.

**A law that keeps (G) and (L) and breaks (S).** A negative unit rests at one owner of each receiver seam with one third on each of its three neighbours, and the seams carry the potential field of these charges, one third on each of the nine seams between them. Under the registered step none of the 188 face readings and none of the 1,148 seam readings changes at any of the 16 ticks. Under `unsigned_face_read` five faces read nonzero at tick 1, the largest at 2/3, and 26 seams move. The three receivers read $-7/9$, $11/9$ and $-11/9$ against $-1$, $1$ and $-1$. No owner's Gauss comparison changes at any tick. Under `weighted_face_read` receivers 30 and 86 read $19/18$ and $-19/18$ at tick 1 and receiver 19 separates at tick 9.

**A law that keeps (L) and (S) and breaks (G).** One unit circuit on each of faces 19, 30 and 86 is released together. Under the registered step the Gauss comparison is zero at all 896 owners at every tick. Under `unsigned_seam_write` the outward sums of 31 owners change at tick 1, the largest by 16/3. The two owners of receiver 19's seam read $-4$ and $4$, those of receiver 30 read $0$ and $-10/3$, and those of receiver 86 read $10/3$ and $2/3$. Under `weighted_seam_write` 16 owners change at tick 1, the largest by 7/6, with $-7/6$ at one owner of receiver 30 and $7/6$ and $-7/6$ at the owners of receiver 86. The owners of receiver 19 record no change in 16 ticks, and its seam reads 2 against 1 at tick 1. From the unit circuit on the launch face of the row's rank-49 record, `unsigned_seam_write` moves the sums of 10 owners at tick 1 and reaches the owners of the three receivers at ticks 14, 7 and 11.

**A law that breaks (L) alone.** After the receiver circuits `wider_seam_write` reads $44/27$, $43/27$ and $40/27$ at the three receivers against 1 at tick 1, with every Gauss comparison at zero.

**A law that keeps all three.** `other_time_unit` reads $15/8$ against 1 at each receiver at tick 1. The receivers separate two members of the forced family, so the weights are readings that the requirements leave free.

**Level 1.** On the declared chart of the registered Level 1 sphere the resting state is the exact potential field of the charges of the row's Level 1 record: a negative unit at owner 11 and thirds at owners 13, 15 and 36. Under the registered step none of the 27 face readings and none of the 105 seam readings changes in 16 ticks. Under `unsigned_face_read` all 27 faces read nonzero at tick 1 and 101 seams move. From the unit circuit on the face of the booked route, `unsigned_seam_write` changes the sums of 18 owners at tick 1, the largest by 4, and owner 5 of the receiver seam from 5 to 21 reads 2/3. [All readings by tick](forced-step.json)

## What this does and does not show

**Shown.** Inside the class of linear two-stage steps each factor of the face step has one requirement that forces it together with face locality. (G) forces the seam write. (S) forces the face read. On the camera the local entries of both tables number 2,256, and the requirements leave 376 numbers, of which 188 reach the seam readings. A step outside the forced family gives readings that the receivers of the row separate from the registered step, on the same chart and from the same states.

**Each requirement is an equivalent form of its factor.** On a chart with one cycle per face, (G) with (L) holds exactly when $M = C\Lambda$, and (S) with (L) holds exactly when $N = VC^{\top}$. The theorem states that the class holds nothing else and counts the dimension. It derives neither requirement from the record process.

**Declared.**

- **The chart.** Which faces exist fixes $C$. A different enrollment or a different joining of faces gives another $C$ and another recurrence.
- **The weights and the time unit.** $K_f = h^2/A_f$ with $h = 1/3$ is one number per face. `other_time_unit` meets every requirement and gives other readings.
- **The class.** Linear, two stages, one number per seam and one per face, the same tables at every tick.
- **Gauss.** (G) asks the step to keep each owner's Gauss comparison, which the seam rule at gain one books. The audit of 10 December lists that rule among the declared pieces. The seam write follows from keeping the comparison with locality.
- **The resting state.** (S) concerns a supplied state. No registered operation relaxes a field to its potential field, and the field left by booked exchanges keeps Gauss and can hold circulation. (S) also fixes unit weight on every seam.
- **Equal weights on a face with several cycles.** None of the 25 charts has such a face. Where one is supplied, the declared $C$ takes the weights equal and the requirements allow others.

**The row.** The step has one number per face, so the row keeps one transverse channel per momentum. A tick is one application of the step and no observer's calibrated clock, so no limiting speed on an observer's clock follows. This directory changes no grade and no expected mark. [Row 29 readings](../README.md) · [Audit of 10 December](../../AUDIT_20261210.md)

## How this differs from the existing selection results

**The classification of the local quadratic action.** It takes a real quadratic action on the seam potentials of the twelve-port carrier with 30 seams and 20 triangular faces. Gauge invariance and strict face locality of the Hessian give $C^{\top}\mathrm{diag}(w)C$, and the sixty rotations reduce the weights to one coefficient. Ampère evolution then follows in continuous time from a supplied Faraday law, a supplied positive energy and time reversal. Here the unknown is the discrete step with both of its tables. No action, energy, bracket or symmetry group enters, the charts are the declared charts of the law with faces of any length and with bridges, and the weights stay one per face. [Local gauge action and conservative field evolution](../../../../../../code/maxwell_local_selection/PROOF.md)

**The bracket of the registered step.** The Collider's study takes the registered step as given and asks which brackets between seam readings and face fluxes on touching pairs it preserves. On charts with at least three faces the answer is one dimension, spanned by the incidence $C$. That result selects a bracket for a given step. Here the step is the unknown and the solution space has one dimension per face for each table. [Collider sphere-field study, statement 11](https://github.com/muellerberndt/large-defect-collider/blob/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_field/NOTES.md)

## Reproduce

From the repository root, with the packages of `requirements.txt`:

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_29.forced_step.forced_step --verify
python3 -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_29/forced_step
```

The first command rebuilds every chart, both dimensions and all readings and compares them with `forced-step.json`. It reads the registered archives of release `20261203-electric-seams-v1`, whose manifest and inputs are recorded with their SHA-256 in the record. The sixteen cohort enrollments are stored in `level1-cohort.json`. To settle them again with the registered kernel, which needs a C++ compiler:

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_29.forced_step.forced_step --cohort
```

From `Lean/`, check the two lemmas for one cycle:

```sh
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_29/forced_step/CycleCirculation.lean
```
