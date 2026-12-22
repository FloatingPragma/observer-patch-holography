# Can a return detect a phase that reverses with direction?

**On 0→4→0 and 0→6→0 it can.** The turn between crossings mixes
the two clock levels. Equal and opposite relative phases then leave
a signal. On 0→1→0 they cancel exactly. The two sensitive contacts
give the response predicted by local clocks and turns alone in Duet.

[Calculation](gradient_echo.py) · [Moving clock and words](TRANSIT.md)
· [One-way axial comparison](../impulse/GRADIENT.md)

## 2a · After the refund

Use the [L0 preparation](TRANSIT.md) with a double at 0, repeated
with a vacancy. All others are singles. Start with blank edges, nine
reserve halves everywhere, a thermal triplet at 0 and independent
uniform upper mixtures elsewhere. There is no initial phase
coherence. Compare these records from the ordinary lottery.

1. On the first face-0 question at 0 require its answer to be wait.
   Sum the other answers. Repeat without this question.
2. Match both approvals on 0→$j$ then $j$→0. Keep tag 4 on the
   single left at 0. Sum every other detector answer. The same sign
   and its hand return. The work of one is fully refunded.
3. Require the next load setting that would send the sign from 0
   to a fresh peer. Score both approving. Use peer 6 for $j=4$,
   peer 4 for $j=1,6$.

Every listed question must be next on all participating lists
from opening through their last required question. The departing
sign counts its sender's ready answer at each crossing. The first
wait adds a question and no ready tick. Every scored event involves
0. As in [the moving test](TRANSIT.md), sum all intervening questions
outside the pending homes. The address factor per step is 13 for
a specified load setting or 25 for a face divided by the number
of lottery entries touching those pending homes. Misses count zero.

The entries below condition on the specified addresses and history
through the refund. The two controls add a relative phase on the
outward crossing and its opposite on return. They leave the
probability through the refund unchanged on these short records.

| Prior answer and via | Sign | Duet | +.01 radian | −.01 radian |
|---|---|---:|---:|---:|
| Wait, 4 or 6 | Double | .699085172 | .699085818 | .699084488 |
| Wait, 4 or 6 | Vacancy | .699090435 | .699090240 | .699090591 |
| Wait, 1 | Either | .698363667 | .698363667 | .698363667 |
| No prior question, 4 or 6 | Either | .700467158 | .700467158 | .700467158 |

Without the wait the first ready filter on the thermal input gives
equal weights on all three lower levels. Even an oblique turn leaves
this mixture unchanged, so the return phase has no effect. The wait
breaks this equality. The oblique records with a wait and successful
onward move have probability about $1.41\,10^{-7}$ per opening.
The probabilities are calculated. The small phase differences are
sensitivity controls with no sampling claim.

## 1 and 2a · Predicting a round trip from holds

Use the [nine preparations and nine analyses](transit.py) for
each retrace separately. They are four-letter words of holds on
the two other edges and ready or wait answers at 0 on face 0.
The analysis always ends with the same specified onward move
as above. Divide each joint probability by its address factor,
keeping the approval and tag weights. Form tables with preparation
columns and analysis rows. Insert between them one of

* nothing, giving $H$,
* a face answer R or W at 0, giving $H_R,H_W$,
* a both-ready hold with $j$, giving $H_P$,
* the paid retrace above, giving $H_M$.

For $X=R,W,P,M$ write $X=H_X H^{-1}$. The rank checks give
one common frame for the nine real entries of a Hermitian triplet
response. Indeed $H=O B$ for analysis and preparation matrices
$O,B$. Inserting a map $X_0$ gives $H_X=O X_0 B$, so $X=O X_0 O^{-1}$.

Set $U=P R^{-1}$ and $K=U^{-1}R$. Up to its scalar peer approval
factor, $U$ is the holding turn. In [Duet](../../candidate.py)
both movements on the sign apply the **inverse holding turn**,
including on the return when both the sender and setting reverse.
The seam phase is scalar on the triplet. The filter at eight
halves is proportional to the one at nine. Thus

$$
 H_M=\eta K^2 H,\qquad \eta=(d_9d_8)^2/2 ,
$$

where $d_n$ is the upper readiness at $n$ halves. The first
movement uses a fresh upper peer, so the selected tag has weight
one half. The return uses that tag at eight halves. Each $K$
contains the inverse factor $1/d_9$, and the carrier filter on
return gains $d_8/d_9$ in probability.

Calibrate $\eta$ from the first entry alone. The result .332492265
agrees with the separate upper rates. The other **480 entries**
across three contacts and two signs agree within $10^{-19}$.
For a shorter check measure one empty-preparation column $v$ and
one empty-analysis-word row $w$ without insertion, keeping the
terminal detector. The joint predictions for the first experiment
above are $wH^{-1}\eta K^2 v$ and $wH^{-1}\eta K^2 Wv$, before
restoring address factors. All twelve agree with direct native
replay within $10^{-11}$ relative error.

## A direction-sensitive control

On departure multiply the ground component by $e^{i\epsilon}$
relative to the other two levels before the turn. Reverse this
on return. Let $Z_\pm$ be the corresponding maps on densities.
Then $M=\eta K Z_- K Z_+$. Remove a common positive scale by
setting $C=K^{-1} M K^{-1}$ and dividing it by the positive ninth
root of its determinant. The result is $Z_- U^{-1} Z_+ U$ since
the ready filter commutes with $Z_\pm$.

The [clock inversion](TRANSIT.md) from R and W gives the two ready
probabilities $p,q$, angle magnitude $\theta=.0625$ and ground
population projector $\Pi$. Put $h=\sqrt{\mathrm{tr}(\Pi U\Pi U^{-1})}$,
the ground survival probability of the holding turn. Set
$r=\sqrt{p/q}\,e^{i\theta}$ in Duet's phase convention and
$z=e^{i\epsilon}$. The two diagnostics are

$$
 \mathrm{tr}(C)=[3-2(1-h)(1-\cos\epsilon)]^2,\qquad
 S=\frac{\mathrm{tr}(R C)}{\mathrm{tr}(R)}
 =\frac{|2+r+(1-h)[z-1+r(\bar z-1)]|^2}{|2+r|^2}.
$$

Indeed the trace of the map $X\mapsto A X A^\dagger$ is
$|\mathrm{tr}(A)|^2$. Expand each phase as identity plus its
ground projection times $z-1$ or $\bar z-1$. The trace of the
product of the two ground projections before and after turning is
$h$. For $S$ insert the ready amplitude proportional to
$\mathrm{diag}(r,1,1)$.

Both native diagnostics give 9 and 1 respectively. At the oblique
contacts $h=.935692194$, so trace 9 forces zero added phase modulo
a full turn in this family. The signed slope
$S'(0)=6(1-h)\mathrm{Im}(r)/|2+r|^2$ is .002651703.
The two controls give $S=1.000022252$ and $.999969219$.
Conjugating both clock and perturbation reverses the sign convention.
The axial contact has $h=1$, hence no sensitivity on this retrace.
The [one-way test](../impulse/GRADIENT.md) used extra delays and
calibrated turns to resolve an axial offset.

**Limits.** The checker encloses the address-corrected tables
rounded to 70 decimal places using 480-bit arithmetic and checks
one cell per native table by replay. Some raw joint probabilities
fall below $10^{-21}$. The inversion assumes equal turn and
filter calibrations on the moving hand. A changed turn on a
crossing could imitate a relative phase. A phase common to all
components is invisible here. For OW-02 and OW-30 the
[kinematic premises](../../../../../Lean/Geometry/CommonWorldKinematicsWitness.lean#L128)
include a mass and a frame. The [spatial momentum implication](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L273)
uses a plane wave on that geometry. This test supplies no
independent momentum, wavelength or inertial rest energy.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.gradient_echo
~~~
