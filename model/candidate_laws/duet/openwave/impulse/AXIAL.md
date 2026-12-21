# When a signed phase across 0–1 becomes measurable

22 December 2026 · Duet L0 · 1 and 2a · OW-02 and OW-30

**One additional reserve half opens a phase measurement at 1.**
On the lower opening every possible record is blind to an added
directional phase on this crossing. On the funded opening, two
ordinary ready probabilities at 1 identify the signed angle relative
to the calibrated turns and clock. Duet predicts zero additional
angle. A whole-wave phase remains invisible on either opening.

[Verifier](axial.py) · [Readings](axial.json) ·
[Prices and clock](../free_age/PRICE_CALIBRATION.md) ·
[Earlier nonaxial test](../free_age/CROSSING.md).
Run from the repository root.

~~~sh
.venv/bin/python -B -m model.candidate_laws.duet.openwave.impulse.axial
~~~

## Which phase could give a momentum?

The [mass-shell identity](../../../../../Lean/Geometry/MassShellKinematics.lean#L52)
starts from mass and frame. The [spatial phase derivative](../../../../../Lean/Geometry/FreeEvolutionPersistence.lean#L157)
concerns the phase of that same plane wave. A comparison would need
a common phase reference, direction and calibrated displacement on
the same free mode as the temporal reading.

Consider first multiplying the entire carried hand on each trip by
$\exp(i k\cdot(x_j-x_i))$ for any supplied positions. For a specified
sequence of recorded moves this multiplies its amplitude by a scalar
of unit modulus. Every branch probability and every conditional
future probability is unchanged. Summing over unreported alternatives
also preserves equality, since distinct load transfers already have
separate records. This applies through cancellation and to adaptive
questions. The comparison offers no superposition of different
carrier locations. A spatially varying ensemble response could still
carry other information.

A different test adds $D(\phi)=\mathrm{diag}(1,e^{-i\phi},e^{-i\phi})$
to the carried triplet immediately after 0→1 and its inverse after
1→0. It changes the excited plane **relative to ground**. Take this
as a candidate phase difference at 1 compared with its neighbours.
The comparison keeps all port matrices fixed. The law itself is
$\phi=0$. Nonzero settings below are sensitivity controls. They
act only on the moving sign, never on the single left behind.

## 1 · Why even a mixed hand cannot report the angle

Use the [three-spare-half control](../free_age/PAYMENT.md).
Put signs $s,-s$ at 0,4 respectively, $s=\pm1$. Home 0 starts on
$e_0$, the others on $e_4$. Begin with blank seams and one spare
reserve half each at 0, 1, 6.

Before the strict stop three spare halves allow at most one written
unit seam, by the work balance. Leaving either endpoint requires two
halves on a blank contact. The new sign placement cannot cancel
directly since the graph has no triangle. A single written edge
cannot pay a face. The only possible next movement is to retrace
that edge, restoring the original placement. Thus a visit to 1 by
the sign at 0 must end by returning to 0.

While the sign is at 1, **neither setting** of a 1–2 or 1–5 load
question can even give a holding turn. Both possible allocations
must be affordable. Only one spare half is left anywhere, and a
fresh move needs two homes above the floor. The verifier checks
all 160 cases covering both signs, both contacts, both choices and
every location of the spare. Admitted holds or returns on 1–0 use
port 1, which preserves ground and the excited plane separately.
They commute with $D$. So do every ready and wait filter and all
reserve and face operations. The other hand alone is measured when
a new single is made.

Pair the records with and without $D$. Inside the visit the two
carried rays differ by $D$, with identical probabilities for every
answer. On return the inverse cancels this factor, restoring the
entire conditional comparison. Induction handles arbitrarily many
excursions, all earlier and later questions and the final sharp
labels. The conclusion covers all finite free histories, including
prefixes that end away. It uses no cancellation of phases between
different paths.

This argument is for the 0,4 placement. No other movement of the
sign through 1 can expose a second phase there. In particular,
the same conclusion holds for a site function nonzero only at 1,
with the phase on each oriented hop its end value minus its start
value. A reference on a second moving hand, a different pair
placement or another interaction at 1 calls for a separate check.

## 2a · A fourth half suffices

Repeat with the fourth half at 2. Use the following guided questions,
keeping immediate approvals and phase 4 on the new single at 0.
Its upper input makes every work answer equivalent. Sum them all.

1. Hold at 0 on 0–6. This mixes the initially sharp scores.
2. Move 0→1. Transfer one reserve half along 6→0→1.
3. Either approve stable face 1, or hold at 1 on 1–0.
4. Ask the holding setting at 1 on 1–2. Read readiness on 1's
   next question of any kind before any further action.

The final holding offer has seven half units at 1 and either six or
seven at 2. In the lower panel both approve but the action is
ineligible. In the funded panel it gives a mixing turn with
unchanged prices. The traveller counts four ready ticks after
generation through this offer. The tick on 0→1 belongs to 0,
and only the second reserve transfer touches 1. The retained
fractions range from .214 to .246 per scheduled trial. No free
lottery frequency or sampling precision is claimed.

For a check through settlement, let the next question be face 1.
Take each answer at 1 separately with all other participants ready.
Refund 1→0, then cancel on 0–4 with setting 0. Both transfers are
eligible. At 4 sum over the work filter before reading the five
native phase probabilities. In the lower panel even these terminal
distributions agree across all three controls for each answer and
setting. All loads are now single, with one unit seam and stable
faces. The verifier checks consent and journal delivery on the
agreed neighbour graph. The continuation is a support check only.
It does not select the earlier ready probability.

| Double at 0 | Lower, either setting | Funded, face | Funded, axial hold |
| --- | ---: | ---: | ---: |
| Native | .807725 | .816160 | .817387 |
| +.7 radian | .807725 | .812342 | .815134 |
| −.7 radian | .807725 | .817328 | .816408 |

Let $v$ denote the output of the calibrated generating, axial crossing
and optional axial holding turns alone. The last two preserve the
score sectors. With $U$ the final mixing turn, $a$ the calibrated
ground-to-excited ready amplitude ratio and $\omega$ the independently
calibrated step, the ground probability at the next question is

$$
g=\frac{|A+B e^{-i\phi}|^2}{N},\quad
A=U_{00}a^4v_0,\quad B=e^{-4i\omega}\sum_{j=1,2}U_{0j}v_j,\quad
N=a^8|v_0|^2+|v_1|^2+|v_2|^2 .
$$

The two sharp ready rates $p_0,p_1$ at price 3.5 give
$g=(p_1-p_{\rm observed})/(p_1-p_0)$. Subtract $|A|^2+|B|^2$
from $Ng$. The two rows with coefficients
$(\Re(2\bar A B),\Im(2\bar A B))$ give cosine and sine with
absolute determinant .004922 and condition number 4.28.
The inversion recovers all three angles for each sign within
$10^{-11}$ in the numerical calculation.

The step $\omega$ is fixed by the separate clock comparison. An
unknown change of that step on this segment could mimic a spatial
offset. In these two settings the measured argument before
subtracting the clock contribution is $4\omega+\phi$ modulo a
whole turn. The test distinguishes added angles in this calibrated
family, including both signs. It does not prove clock rigidity.

A change of local phase frame must also transform its port maps.
Without their independent calibration an offset could be assigned
to the apparatus. Even with them fixed the angle here is a relative
hand reading. No common spatial wave phase, physical wave number,
second momentum or inertial rest energy follows.
