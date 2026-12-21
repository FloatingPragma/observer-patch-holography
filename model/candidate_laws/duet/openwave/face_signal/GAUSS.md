# A five-unit change that free Maxwell steps cannot produce

**On the paper's icosahedral cell, identifying Duet's signed seams
with the electric field makes every face release longitudinal.**
Even many unobserved source-free steps cannot change the local flux
in the way the five participants record. The same calculation predicts
the amount of work they receive. This tests a field identification.
It leaves other ways of inferring fields from the records open.

[Archive reader](archive.py) · [76 comparisons](archive.json) ·
[Exact calculation](gauss.py) · [Orientations and receipts](gauss.json)
· [Different one-step test](../PLATEAU_WAVE.md)

## 2a · Two consecutive reports

In [trial 0 of the unsteered calorimeter](../calorimeter/README.md),
home 1 compares two successive reports of face 1, ending on its 198th
question there. On its own ready counts 398 and 399 the signed sums
are **4 and −1**. All five already have both cancellation records.
A free-field account under the identification below predicts 4 again.
The signed repair predicts −1 and a credit of three units. Both appear.

Use all 24 [archived runs](../calorimeter/runs.json.gz). Reconstruct
the membership lists from an [independent journal](../calorimeter/audit.py).
For each face remember its last reported sum, including on waits.
Retire that reference if a matter exchange touched any of its edges
or a neighbouring face was paid. These events share participants with
the face, so its participants can order them by matching their journals.
At the next question use only the previous sum and whether everyone
agreed. Hold out both the new sum and the entire bill. The forecast for
an approved sum of magnitude at least three is a change of five towards
the other sign and credit $2|\rho|-5$. Otherwise predict no change
and no credit.

| Eligible comparisons | Number | Result |
|---|---:|---|
| Approved, profitable | 76 | Every signed change and amount predicted |
| Approved, stable | 523 | Unchanged |
| At least one wait | 128,786 | Unchanged, including 15,385 above threshold |

Of 78 paid events, two lack a clean prior reading. They are listed
separately. For **64** of the 76 matched pairs the five participants
already had both strict records by the earlier question, propagating
knowledge only through approved contacts. No schedule times are
compared. The two held-out values test consistency of the archived
process with the declared rule. They are not an independent
measurement of electromagnetism in nature.

## 2a · A direct test with the pair already gone

In the [five-release preparation](TRAIL.md), consider home 15 on
face 9 just before the fourth release. Take three consecutive face 9
offers. Home 5 alone waits on the first. Everyone agrees on the next
two. The incoming signed sums on 15's three ready ticks are
$(-3,-3,2)$ or $(3,3,-2)$ on reversing the preparation. All five
payees work. The wait changes nothing even above threshold. The
successful comparison changes all five edges. Face 5 remains enabled
through the last reading, so all three events precede settlement.
These are positive native examples with specified contacts.

The repeat itself needs no scheduled offer. After face 9 releases,
a face 9 question has weight 25 and the last release at most $25d^5$.
The chance to reread before settlement thus exceeds .5298. The
intervening questions can redistribute reserve and leave every seam
unchanged. The bound concerns one reread, not the three-offer example.

## 1 and 2b · Which cell and which implication?

Use the [paper's paired equations](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1509)
and the [scaled Ampère hypothesis](../../../../../Lean/Screen/ScaledMaxwellStability.lean#L278).
In this interpretation the 20 homes are triangles. The 12 oriented
pentagons correspond to vertices, the 30 shared edges to seams.
Let $D$ be the 20 by 30 incidence on homes and $C$ the 30 by 12 matrix
of coherently oriented pentagons. Then $D$ acts as the triangular
curl and $C^T$ as the 12-port boundary. The [calorimeter orientation](../calorimeter/README.md#1--calibrating-the-subtraction)
fixes a common convention and the checker gives every sign relative
to the native face list. In particular $DC=0$ and $C^T C=5I-A$ with
$A$ the icosahedral adjacency.

Take simultaneous values **within each five-edge measurement** and
identify those readings with entries of $E=e$ on two field cuts.
A single participant can form $\rho_f=c_f^T E$, where $c_f$ is column
$f$ of $C$. No comparison with distant clocks enters. For any
intervening field step,

$$
\Delta E=h(D^T B'-J),\qquad
\Delta\rho_f=-h c_f^T J .
$$

This is [boundary of the codifferential](../../../../../Lean/Screen/TemporalMaxwellEvolution.lean#L130)
and [scaled Gauss propagation](../../../../../Lean/Screen/ScaledMaxwellStability.lean#L320).
Sum over any finite number of steps. The magnetic field cancels for
every step independently, whatever its initial value or step size.
With zero current, or any current of zero boundary, the change is zero.
The archive measures absolute change five. In native units a per-edge
error strictly less than half a unit on both readings still excludes
zero by the triangle inequality. The recorded integers are exact.

At one release let $s=\mathrm{sign}(\rho_f)$. Duet writes
$\Delta e=-s c_f$, so the change at port $f$ is $-5s$ and each of its
five neighbours gets $+s$. If a current is admitted, its integrated
component along $c_f$ is fixed. In particular
$\langle c_f,\sum hJ\rangle=5s$ and $\|\sum hJ\|\ge\sqrt5$.
A star impulse $s c_f$ attains this bound for the boundary equation.
This does not establish a complete sourced Maxwell evolution.
A magnetic control in the checker changes each of the five entries
while preserving their signed sum. One unit of edge current changes
the sum by one.

The zero-current exclusion also survives fixed strictly increasing
edge-by-edge calibrations and an Ampère magnetic term $P D^T u$ with
fixed positive diagonal $P$. Project with $c_f^T P^{-1}$. The magnetic
term still cancels. The five contributions of a release have the same
nonzero sign. This extension uses the individual changed edge records,
as in the direct test. Changing calibrations, unresolved non-simultaneous
readings and different field observables require their own tests.

## The positive prediction for work

The [three calibration loops](../calorimeter/loops.json) fix
$K=(25I+6A+A^2)/120$ on neutral port vectors. Then
$P_L=C K C^T$ projects onto gradients, and $P_T=I-P_L$ onto the
orthogonal curl sector. The checker verifies both projectors in
integers after multiplying by 120. Their ranks are 11 and 19. See
also the [minimum-energy decomposition](../../../../../Lean/Screen/PositionSpaceMaxwellAction.lean#L488).
The distinction depends on the cell. A circulation on the graph of
homes is a gradient on this icosahedron.

In particular $P_T c_f=0$. With all loads single only face releases
can change $e$, so $P_T e$ stays fixed. It need not vanish. On both
[matched routes](TRIGGER.md) its squared norm is $16/15$. The changing
part has squared norm $\rho^T K\rho$. Subtracting $s c_f$ decreases
it by exactly $2|\rho_f|-5$. That is the face credit in Duet work
units. In both four-release arms the sequence is
$(89,74,59,44,29)/15$. The five-release arm adds $104/15$ at its
start. The [shorter discharge at equal cost](MIRROR.md) jumps directly
from $104/15$ to $59/15$, paying three. No factor converting those
units into a measured electromagnetic energy is inferred.

**OW-29 remains open.** The clock effect is real on these observer
records. Its variation is entirely in the longitudinal part of this
particular electric reading. Polarization currents or a field assembled
from other readings remain possible. The graph with twelve pentagonal
faces uses a different curl and is outside this exclusion. Recovering
a free transverse signal in calibrated space still requires identifying
the fields and their evolution and testing the predicted travel times.

## What two payments alone determine

There is a positive reconstruction with a narrower claim than a free
wave. Give an approved profitable face one symmetric radial current
impulse of magnitude $x>0$ **per edge**, with direction set by its
earlier sum. Allow an unknown common conversion $g>0$ from the drop
in squared norm to credit. With $r=|\rho_f|$, the credit is

$$
W(r)=g(2rx-5x^2).
$$

Use only the first two matched pairs of earlier magnitude and credit
in the [archive comparison](archive.json), namely $(4,3)$ and $(3,1)$.
Their slope and intercept force $gx=1$ and $gx^2=1$, hence **$x=g=1$**.
With the first bill alone, $x=3/5$ at $g=1$ also works. It predicts
$9/5$ instead of one for the second.

[Exact reconstruction](source.py) · [Counts](source.json).
The two-bill fit reproduces the remaining 74 credits, including 13
units at magnitude nine, and the outgoing signed sums on all 76
transitions. Eleven of twelve faces have two or more distinct magnitudes
and independently give the same fit. Face 9 has only one observation.
This is a retrospective test. The observations were available before
choosing the reconstruction. It assumes a common impulse, a signed
earlier reading, knowledge of which faces released and the quadratic
work law. More general currents can give the same bills.

For a positive field representation **after the last cancellation**,
use only the changing longitudinal sector. At each release let
$\phi=-K\rho$, $E=-C\phi$, vector potential zero and $B=0$.
In unit event steps set $J=s c_f$ from the earlier sign and the
approved release, zero on unchanged steps. Since $C K C^T c_f=c_f$,
this gives $\Delta E=-J$ and $D E=0$. These are sourced Ampère and
Faraday on this sector. Equivalently, update one scalar potential at
the releasing port by a signed unit, up to a constant. The time label
here orders updates. It is not a measurement of elapsed time.
The projected field predicts the payments. [The paired probe](SILENT.md)
shows why it cannot on its own predict what a new traveller reads.
