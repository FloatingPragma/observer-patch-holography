# Can the field work weigh the tracked charge?

**2a · A field contribution can be isolated.** From the
[moving charge](ELECTRIC_TRACK.md) and an independent
electric reading the L2 observers infer a mean cost of
**0.0532** in the kinetic units of the Loom action for
the varying longitudinal field of the minority.
A nominal individual 95% interval is [0.0257, 0.0906].
This measurement removes every stationary contribution,
including any constant rest energy.

**1 · What pays for transfer?** Charging all source work
to the disappearance of pairs fails. In 209 writes with
no pair loss the measured source work is 67.81 ± 11.93.
A constant price per discrepancy cannot supply it.
An additional energy account leaves that price undetermined
until the observers can read the account independently.

[Calculation](track_work.py) · [Checks](test_track_work.py)
· [Finite arithmetic](ElectricTrack.lean) · [Electric action](ACTION.md#work-and-stability)

## Separate the changing electric field

Take the [same preparations, openings and receivers](ELECTRIC_TRACK.md#1--what-persists).
The first column \(x_t\) of X marks the actual minority
address. In each settlement subtract its own time average,
giving \(b_t=x_t-\bar x\). With the fitted minority gain g
the central electric field of least squared norm with
outward sums \(g\sigma b_t\) is
\[
 e_t=g\sigma D^T G b_t .
\]
Indeed \(DD^T G b_t=b_t\) and every alternative differs
by a circulation orthogonal to this field. In the action
the source generator has squared norm \(1/6\). The
associated kinetic cost is therefore
\[
 \frac1{12}\|e_t\|^2=\frac{g^2}{12} b_t^T G b_t .
\]
Averaged over the 213 L2 openings this gives
\(0.06300445\,g^2\). The first eight Maxwell gradients
contribute 0.01847385 of the coefficient. Their orthogonal
complement contributes 0.04453060. Use one common g for
this split. Substitute 0.91891 and transform the two
positive endpoints of its Gaussian interval with standard
error 0.14296. The point estimate is a substitution, so it
includes the upward bias from squaring a noisy gain.

This is the cost of the selected component in isolation.
The total field also includes interference with the other
charges, circulation and noncentral terms. The estimate
conditions on the declared instruments and the signed
two-population source model. Choosing a different static
reference changes the unsubtracted field energy.

## Compare intervals with and without a lost pair

Reveal the paired transaction words for this separate
measurement. From the first lone opening until the opening
of the final write, no strict repair occurs. In the final
write exactly one pair disappears. Use every transfer f
in each group. Let o be the electric opening average and
c the closing. Use both [work conventions](BALANCE.md#what-the-source-pays-in-one-step),
\[
 W_s=f^To/6+\|f\|^2/12,\qquad W_m=f^T(o+c)/12 .
\]
The first estimates the change in kinetic cost at fixed
links with the source applied before the loop kick.
The second estimates the source term in the midpoint
identity, which also has a nonlinear remainder. Their
conditional error variances are \(\|f\|^2/(36s)\) and
\(\|f\|^2/(72s)\) with \(s=1/3\). Selection uses load
and appointment records, independently of these meter
errors in the specified model.

| L2 transfers | Number | Source first | Midpoint |
|---|---:|---:|---:|
| All continuing writes | 1,707 | 67.81 ± 11.93 | 84.22 ± 8.43 |
| Continuing without 6093 | 911 | 40.30 ± 8.71 | 38.10 ± 6.16 |
| On closed minority paths | 251 | 9.33 ± 4.57 | 10.89 ± 3.23 |
| Closed paths without 6093 | 88 | 0.39 ± 2.71 | 1.88 ± 1.91 |
| Four final writes | 41 | 0.00 ± 1.85 | 1.44 ± 1.31 |

The ± figures are one model standard error. The rows overlap.
On L1 the continuing totals are 5.77 ± 3.27 and 4.80 ± 2.31.
These data have already been examined.

**A check on what moved.** Starting at the minority address,
follow it through every appointment up to the last opening.
Keep a list of visited homes, appending each new crossing.
When it reaches a home already on the list, retain the
closed part as one loop and remove it from the list before
continuing. The 63 closed paths use 251 distinct crossings.
Another 79 crossings remain open. The signed sum of currents
on the selected paths has zero outward sum at every home.
Any price depending only on the present address telescopes
on those paths. The midpoint work there is resolved on the
full sample and inconclusive without 6093. Other charges
and fields can change during a return.

**A check on the rest of the field.** Project f onto
circulation using \(I-D^TGD\). Apply both work calculations
with the projected current. The L2 continuing totals
are 74.53 ± 8.56 and 85.69 ± 6.05. Omitting 6093 gives
36.09 ± 6.22 and 42.84 ± 4.40. The expected gradient
midpoint contribution telescopes to the change in
\(q^TGq/12\) for the actual total relative charge q.
It is 1.68 across the four intervals. The readings are
consistent with a large circulating contribution.
A separate check uses an orthonormal basis built from rings.

## 2b · What could fix a rest price?

Consider the specific account in which each discrepancy
stores the same fixed energy m. With A strict repairs the
account releases \(2Am\). If it alone supplies the source
work, every continuing interval above must give zero.
That prediction fails for any m at the stated precision.
This tests that particular payment rule. Free motion,
energy exchange with the other field components and
controller work are separate possibilities.

Allow a further payment B. At fixed recorded transfers,
\(W=B+2Am\) is unchanged by
\[
 m\longmapsto m+h,\qquad B\longmapsto B-2Ah .
\]
Neither variable enters the conditional [Loom update](law.py).
A common scalar phase on a transported hand also cancels
from every sign probability. No coherent sum of different
recorded transfer paths enters that detector. The measured
relative doublet phase is a different observable.

One independent account of B on an isolated loss with
\(A=1\) would give \(2m=W-B\) **if** the balance included
every energy exchange in the same units. The present
journals supply no such meter. Even that comparison would
require a separately established mass interpretation, a
proper clock and an independently identified species.
These are simulated Loom readouts. The final law remains open.

~~~sh
python -B -m model.candidate_laws.unison_loom.track_work
python -B -m pytest -q model/candidate_laws/unison_loom/test_track_work.py
~~~
