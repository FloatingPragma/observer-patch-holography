# Would the earlier route have to change gravity?

**Conditionally, yes.** The vacancy returns to home 494 by
three routes. For the next 115 writes its track agrees in all
three histories. Its electric readings retain a difference.
Two interpretations of those readings constrain gravity.
Both need a physical detector calibration and null balance.
Neither is a measurement of gravity.

| Detector hypothesis | Consequence if the other premises hold |
|---|---|
| Three fluxes through parts of one charged surface | The same geometry cannot describe all three preparations on every tested collar. |
| Three linear readings of one electric vector | At one tested event the largest difference in null Ricci contractions exceeds $0.00512\,\kappa/\gamma^2$ under the zero-offset calibration. |

These are separate hypotheses. The [existing flux construction](../../CURRENT.md)
specifies only the sum. A single uniform vector projected onto the
area normals of a closed surface always has zero net flux.
Identifying those projections with a three-axis meter would
already contradict the nonzero sum.

[Flux plan](SHELL_PLAN.md) · [Flux reader](shell.py) · [Flux results](shell.json)
· [Vector plan](PLAN.md) · [Rank reader](rank.py) · [Rank results](result.json)
· [Finite algebra](Return.lean) · [Replay](../REPLAY.md)

## 1 · Change the route, keep the later transactions

On L3-1804 take the [twelve moves and both shortcuts](../../README.md).
Use pilot 000, pilot 100 and first bypass 100. Run all three
again with independent fresh loop and close errors and repeat
the last once more. In every case homes 494 and 0 unpack
identical active records within that settlement, ending at 316.
The settings change one or two opening orders on 199. The
signed paths rejoin by 201. All later transaction words match.
Use the active labels at their origins, one reference increment
$\pi/(6\log3)$ per write. This matched preparation compares
possible outcomes across experiments. No receiver is credited
with direct access to a different history.

## 2a · Three sectors around the moving charge

At each closing from 202 through 316 take the three signed
outgoing reports of the vacancy's current home. Identify that
home by following the discrepancy through singles in each journal.
In each triple remove the mean. This keeps the part that the
charge sum misses. Use the pilot long trip minus the average of
the two shortcuts, normalized to a unit vector across the track,
as a fixed direction for all the new readings. The independent
closing errors have variance three. The new long-minus-average
projection has variance $3(1+1/4+1/4)=4.5$.

| Measurements | Count | Long versus both | Repeated shortcut | Long versus first | Earlier fresh comparison | Combined versus first |
|---|---:|---:|---:|---:|---:|---:|
| Tracked vacancy | 115 | 5.27 | 0.85 | 5.33 | 3.93 | 6.55 |
| Other selection of charged homes | 746 | 9.60 | 1.83 | 10.85 | 9.92 | 14.69 |
| Tracked, charge changed from opening | 96 | 4.89 | 0.82 | 4.81 | 3.52 | 5.89 |
| Charged homes, changed from opening | 618 | 8.93 | 1.46 | 9.86 | 8.88 | 13.26 |

Values are standard errors above zero. For long versus first
use the corresponding pilot difference and variance six.
The earlier [independent meter run](../README.md) gives a
second measurement of that contrast. The combined reading
uses their average, variance three. This improves meter
precision on the same start. The other selection keeps all
non-unit closing loads on a disjoint set of homes. The
selections overlap and the analysis is exploratory.

The last two rows are follow-ups. The physical point-charge
construction uses the discrepancy from one, whereas the measured
sum is a **change from initialization**. At 19 tracked closes
those are different tests of nonzero charge. Even on the 128
other selected events with zero change the combined score is
6.38. This detector alone cannot identify the enclosed charge.
Under a convention that identifies only changes, the main
tracked comparison of 4.89 misses the planned threshold of five.
The combined 5.89 still resolves.

## 2b · What follows on a charged surface

Suppose each signed reading is a flux through one of three
fixed sectors of a small closed surface around the same
vacancy. Subtraction of a common initial sector flux is allowed.
Suppose the total electric flux is the same nonzero value in
the compared histories and the magnetic flux vanishes.
Assume a common event identification and geometry throughout
a connected open spacetime neighbourhood of that surface.
The interior can contain charge. On the neighbourhood itself
require smooth source-free Maxwell fields, non-null everywhere.
Here non-null means that the two electromagnetic invariants
do not vanish simultaneously.

Suppose all other null stresses agree there. The [OPH null
balance theorem](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2768)
at common positive coupling implies that common geometry gives
equal Maxwell stresses. Indeed their difference vanishes on
every null direction, hence is proportional to the metric.
Both traces vanish.

There is a useful consequence of [Rainich theory](https://arxiv.org/pdf/gr-qc/0212085#page=7).
In a shared orthonormal frame the stress gives the Hermitian
outer product of $E+iB$. Its real part comes from the spatial
stress and energy, its imaginary part from the momentum density.
Thus the complex two-forms $F+i{*F}$ differ by a phase $z$.
This phase is smooth wherever the field is nonzero. Both
complex forms are closed by the vacuum Maxwell equations.
So $dz\wedge(F+i{*F})=0$. For a non-null field the square of
this complex two-form under wedge is nonzero. Wedging with it
maps one-forms injectively to three-forms. Thus $dz=0$, and
the phase is constant on the connected neighbourhood.

The same phase rotates the total electric and magnetic fluxes.
A fixed nonzero pair admits only the identity rotation. Hence
all three sector readings must be identical in expectation.
The measured difference challenges that joint hypothesis.
On one fixed leading geometry the same argument forces a
difference of Maxwell null stresses somewhere. With equal
other sources, null balance then predicts a difference in
the first curvature response. No magnitude or direction of
the pull is identified by this argument.

A simple control shows why the premises matter. In a local
vacuum patch take a uniform electric field with no magnetic
field and rotate it to a pure magnetic field by duality.
Both have the same stress and zero total flux through a
closed surface. Their electric sector readings differ.
Unresolved null regions, unrelated apertures, altered material
sources or a non-Maxwell medium also leave the inference open.

## A second test with a point detector

Suppose that at each matched event a single real linear
calibration $K$ takes the local electric vector to the three
conditional mean readings. The matrix may vary across events.
Require $\|K\|\le\gamma$, zero offset and a common orthonormal
frame across the three preparations at that event. The field
has a definite classical value conditional on the preparation.
Mean stress of a random field need not be stress of its mean.

Stack the three mean vectors as the rows of $M$. Write
$q$ for the common change in load from initialization.
The exact [Gauss condition](../../CURRENT.md) is
$M\mathbf1=q\mathbf1$. Choose disjoint contacts by
greedily admitting homes in address order and skipping
neighbours of any admitted home. Keep 250–316 with $q\ne0$.
For the two orthonormal rows of $H$ perpendicular to
$\mathbf1$, put $A=HMH^T$. In this basis

$$
 \det M=q\det A .
$$

The pilot determines the 2,048 largest absolute two-dimensional
determinants among 12,409 eligible events, and their signs.
Only the independent fresh readings enter the estimate.
With rows $(a,b),(c,d)$ of the observed contrast, take
$x=(a,b)$ and $y=\mathrm{sign}_{pilot}(d,-c)$.
Then $x\cdot y$ estimates the oriented determinant.
The vectors $(x+y)/\sqrt2$ and $(x-y)/\sqrt2$ have independent
errors of variance three per component. The difference of
their total squared norms divided by two gives the signed
sum. Bound each noiseless power by inverting its noncentral
chi-square law. Use the same method on all nine readings
per event to bound $U=\sum\|M\|_F^2$.

| Test | Measured sum | Interval for mean sum | Upper bound on U |
|---|---:|---:|---:|
| Three routes | 2,635.73 | 1,202.12 to 3,877.41 | 19,391.32 |
| Last two routes identical | −230.69 | −1,569.42 to 1,108.77 | 19,092.29 |

Each power tail uses $10^{-5}$. Allowing either sign uses
five tails per row including the upper energy bound.
These conditional limits omit calibration uncertainty.
The four unused sum coordinates give two-sided Gauss
power tails 0.625, 0.544, 0.948 and **0.000216**.
The low scatter on the repeated shortcut warrants caution.
A separate check on each sign of $q=\pm1$ gives positive
lower determinant sums 368.22 and 223.55. A common additive
offset across **all** events leaves the contrasts unchanged.
At least one of those two groups keeps an absolute row sum
of at least one after subtraction. Thus rank three survives
such an offset. The numerical bound below keeps zero offset.
An arbitrary baseline at each event could remove the common
sum and defeat the rank argument.

Let $s_i$ be the smallest singular value of $M_i$. Since
$|q_i|\ge1$, the lower signed sum $L$ satisfies
$L\le\sum |\det M_i|\le\tfrac12(\max s_i)U$.
At some matched event $s>0.12398$. Here $K$ is invertible.
Take a unit $n$ orthogonal to the first electric and magnetic
vectors. Since the electric rows form $MK^{-T}$, their
projections on $n$ have total squared norm at least
$s^2/\gamma^2$. One of the other two therefore changes
$T_{00}-T_{nn}=E_n^2+B_n^2$ by at least $s^2/(2\gamma^2)$,
whatever its magnetic reading.

Choose a spatial triad with third axis $n$. Let $L_j$ be
the change of the sum of Maxwell null stresses on the
two rays $(1,\pm e_j)$. Tracelessness gives
$L_1+L_2-L_3=4\Delta(T_{00}-T_{nn})$. Some ray has absolute
stress change at least $s^2/(3\gamma^2)$. At common positive
coupling with equal other null stresses and null balance,

$$
 \max |\Delta\mathrm{Ric}(k,k)| > 0.00512\,\kappa/\gamma^2.
$$

[Lean](Return.lean) checks scalar identities in these arguments.
The measured powers, matrix inequalities, detector interpretation,
differential equations and spacetime identification have separate
arguments. An instrument measuring three unrelated fluxes, or
a source with other compensating stresses, need not satisfy
the point-detector result. A gravitational measurement on a
named light bundle or a complete stationarity argument remains open.
