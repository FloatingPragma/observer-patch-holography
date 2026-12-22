# Predicting a paired phase reading on free routes

**Two moving probes can predict their phase product at cancellation
from the payments, turns and clock answers along their own routes.**
The second meeting can be on a different edge. A refund and a new
payment can leave total work unchanged while changing the predicted
phase. The direction of travel matters.

[Checker](route_phase.py) · [Twelve histories](route_phase.json) ·
[Detector preparation and draws](SECOND_PHASE.md) · [Angle calibration](WORK_PHASE.md).
Run `python -B -m model.candidate_laws.duet.openwave.route_phase`
from the repository root.

## 2a · The prediction before either detector answers

Start with the same two probes as in [the four-contact
comparison](SECOND_PHASE.md), with a vacancy at 5 and a double at
6. Supply the multiplier $uz$ at 5 and $w$ at 6. Use the same or
opposite random rotation, keeping the actual angles hidden. Follow
each sign $s=-1,+1$ while it is identifiable. The theorem uses
records on which the probes survive to their common strict repair
without any earlier strict interaction of either. On the two-pair
openings below, match a strict first question of 0 with 1 on both
of their records. The two remaining signs can then be traced
unambiguously. The probes may also have moved before this contact.

For each question at the current holder retain its kind, homes,
incoming prices, port and choice where applicable, the ready or
wait answers, whether a load turn occurred, the displacement and
the outgoing prices. Include both ready answers and the agreed price
change at cancellation. **Withhold both terminal work labels and
phase tags.** The predictor uses no signed edge labels. It needs the
known preparation, the local analyzers and the calibration of a
unit crossing. A proposal order compatible with the local lists is
only a way of evaluating them.

On each actual odd displacement let $W_i$ be the sum of the two
prices before minus their sum after. At cancellation let $R$ be
the increase in that sum. Compute

$$
 A_s=\sum_{i\ {\rm moving}\ s}\frac{W_i-1}{2},
 \qquad I_{\rm same}=R-1-A_+-A_-,
 \qquad I_{\rm opposite}=A_+-A_- .
$$

For each probe form a reference vector starting at
$(e_0+e_3)/\sqrt2$. At each question at its holder apply the
ready or wait filter in [Duet](../SPEC.md) at the recorded price
and normalize. This includes the holder's ready tick even when a
partner waits. Apply the incoming port turn on accepted load
contacts, including holds. Change homes on a displacement and
follow the final exchange to the actual detector. Omit link phases
and the joint sign in this reference. With $h$ the receiving home,
$\phi_h=1$ on even homes and $i$ on odd ones, put

$$
 c_s=2\eta\,\overline{\phi_h v_{s0}}v_{s3},\qquad
 \eta=(2+2\sqrt{22})/15 .
$$

Define two complex numbers for this history,

$$
 Z_{\rm same}=\frac12 c_-\bar c_+\exp(i\theta I_{\rm same}),\qquad
 Z_{\rm opposite}=-\frac12 c_- c_+\exp(i\theta I_{\rm opposite}) .
$$

The conditional mean of the product of final phase contrasts is
$\operatorname{Re}(uZ)$ for the chosen preparation. The formulas
use $\theta=5/18$ from the native rule. A calibration error
$\delta\theta$ alone can change the prediction by at most
$|Z||I|\,|\delta\theta|$. Bounded reserve does not bound the
number of trips. A measured angle of finite accuracy therefore
needs a stated route range.

## 1 · Derivation

On the incoming edge write $e$ for its signed label and $f$ for
the gain in load of the lower numbered home. For a displacement
$f=\pm1$. The rise of squared cost is $1+2ef$. On an odd move
this is $W_i$. A probe arriving at the lower home has $f=s$ and
sees the adjoint link. Arriving at the other home gives $f=-s$
and the forward link. In either case the relative phase of the
doublet changes by $\theta ef/s$. At the final exchange the same
direction rule applies to the incoming hands. Since two units of
load cost disappear, $ef=(1-R)/2$ there. The cumulative rotation
on hand $s$ is therefore

$$
 s\theta\left(A_s+\frac{1-R}{2}\right).
$$

All preterminal operations on the tracked hand preserve the two
blocks. Its relative multiplier commutes with the filters and
turns. A displaced single going the other way can be measured
without measuring the signed hand. Thus the chance of the retained
history is independent of the hidden rotations. The strict sign
commutes through the turns and exchange. Inserting the two
rotations into the [joint detector formula](SECOND_PHASE.md)
gives the displayed indices by subtraction and addition. This
argument does not assume a shortest path, fixed prices, or an
absence of intervening face releases.

## 2b · A free comparison including missed meetings

Use the positive writer at 0–1, $P=4$, $u=i$ and the same
rotation. Keep all proposals free. Match setting 0 and a strict
first common question on both writers' lists. Count up to eight
questions along each travelling sign, including waits and the last
meeting. Use zero on a failed match or a missing meeting within
that limit. On success let $m$ be the prediction above and $m_0$
the prediction with the link rotation on both probes suppressed,
including on their final exchange. The control retains the prices,
turns, joint sign and measurement. For the measured product $Y$
score

$$
 \operatorname{sgn}(m-m_0)\left[Y-\frac{m+m_0}{2}\right],
 \qquad \operatorname{sgn}(0)=0 .
$$

The expectation on every retained history before the two detector
answers is $|m-m_0|/2$ under Duet and its negative under this
control. The histories themselves have the same probabilities
because the link phases preserve all preterminal branch weights.
Even a failure to identify a route contributes zero in both arms
when decided from these records alone.

The direct subset in [the detector comparison](SECOND_PHASE.md)
with final setting 0 has probability $1.8296181\,10^{-6}$ including
both arrival orders. It gives $m=-.15187082$ and $m_0=-.02331053$.
Every other retained route contributes with the same orientation.
The mean per opening is therefore **above $1.17\,10^{-7}$** under
Duet and below $-1.17\,10^{-7}$ under the control. This is a
lower bound on separation in an unrestricted lottery. It makes
no estimate of a typical signal size or laboratory resolution.

## Direct route checks

The checker builds the records on real instrument branches, then
predicts both product contrasts from the reduced lists. It compares
them with the full terminal detector for $u=1,i,(3+4i)/5$ and the
four hidden phases. It also checks the independent control. The
weights in the receipt refer to individual proposal sequences and
earlier answers. They give positive support, with no frequency claim.

* **Same clocks, different trips.** After the two arrivals give each
  probe two more load questions on its entry edge. At 0–6 choose
  1,1 for two holds or 0,1 to go back and return. At 1–5 use 0,0
  or 1,0 respectively. End at 0–1 with setting 0. Write $p,n$ for
  the return choices on the positive and negative signs. Both have
  four ready ticks and the same final prices throughout. The two
  indices are $(2e+p+n,n-p)$. Turns also change, so compare against
  each route's own reference.

| $p,n$ | Same rotation | Opposite rotation |
|---|---:|---:|
| 0,0 | −.194431 | −.009012 |
| 0,1 | .071742 | .104799 |
| 1,0 | −.135405 | −.107377 |
| 1,1 | .102841 | .107838 |

These entries use $e=1$ and $u=(3+4i)/5$. The receipt also checks
the reversed writer.

* **A wait and a crossing.** Give 6 reserve 5 and 5 reserve 4.
  After 6 moves to 0, let 5 wait on a reserve offer to 1, then
  pay two halves to 1. Move the double from 0 to 1 and cancel
  at 1–5 with setting 1. Both probes give three ready ticks.
  Both final contacts give $R=1$. The earlier crossing still gives
  $(e,-e)$, with held readings $(-.096545,.219384)$ and
  $(.025988,.156866)$ respectively for $e=1,-1$.
* **The other detector order.** Return to $P=4$. After the writer,
  pay a half from 6 to 15, move the double there and cancel at
  5–15. The probe from 5 now enters on the lower numbered side
  and is read at 15. Both indices vanish. For either writer the
  same-rotation reading at $u=i$ is $-.0756292$. Attaching $u$ to
  the other probe would give the opposite sign.

The comparison establishes a joint phase response predicted by
work on named histories. No dispersion relation, physical length
per contact, far-field potential or outgoing radiation law follows
from these indices alone.
