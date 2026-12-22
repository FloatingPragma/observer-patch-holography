# Predicting the travelling phase before reading it

22 December 2026 · Duet L0 · 1 and 2a · OW-02, 03, 30

**A whole unit of reserve cancels the difference in admission between
the two triplet scores.** Half the corrected pair payout is independently
one unit. Applying a clock calibration from a different transition gives
a prediction of **.0625 radians per carrier ready mark**.

[Calculation](price_calibration.py) · [Conditional readings](price_calibration.json).
Run `python -m model.candidate_laws.duet.openwave.free_age.price_calibration` from the repository root.

## 1 · A payment and a price response

Open a double at 0 and a vacancy at 1, or the opposite. Use the sharp
ground input at 0, upper $e_4$ elsewhere, blank seams, seven reserve
halves at 0, 4 and 6 and six at every other home. The first own question
at each home reads readiness before any action. No conditioning on
the other participants is needed.

| Home | Price | First ready probability |
| --- | ---: | ---: |
| 0 | 3.5 | $g=.803522574$ |
| 4 | 3.5 | $d=.946368855$ |
| 1 | 3 | $f=.976409827$ |

The slope $b=2\log(f/d)=.0625$ per work unit uses an upper hand
only. Check the same two homes across a single approved reserve
transfer 4→0. Home 4 now reads $f$, and 0 independently gives the
same slope from its change of admission.

In separate trials read the joint reserve gain on the first approved
moving contact. Both 0→4 and 0→6 cost one unit, refunded on retracing.
Cancellation 0→1 gains one. All three write one fresh seam. Using
Duet's common seam price and equal split, the pair releases two units
and the reading per sign is $E=(1-(-1))/2=1$. This subtraction needs
no later hand label. A pair sum alone allows unequal shares.

## 2a · Test whether that amount offsets the measured score gap

Read the first question after strict cancellation at each endpoint.
Let $Q$ be the endpoint's recorded price after the stop. A phase tag
1 or 2 leaves a sharp excited triplet alternative. A 0 or 3 leaves
equal ground and upper weights for the next admission. Tag 4 leaves
a sharp upper alternative. These are effects of the native analyser.
The proposed equality of the excited gap and $E$ predicts

$$
p_{1,2}(Q)=g\,e^{b(3.5+E-Q)},\quad
p_{0,3}(Q)=\tfrac12(g+d)e^{b(3.5-Q)},\quad
p_4(Q)=d\,e^{b(3.5-Q)} .
$$

The projection at the stop erases the preceding hand for this read.
These predictions therefore cover any earlier free history giving
the same price and final tag. Do not restrict the next question to
approvals. Its local ready bit is the outcome of interest.

Use a guided check on the identical opening. Approve the holding load
question 0–6 to mix the ground input. Before 0–1 cancellation move a
reserve half 0→4, do nothing, move one 4→0, or move both 4→0 and 6→0.
This covers all four possible final prices at 1 on the free preparation.
Keep first-offer approvals and sum the noisy work labels. Both signs
give the following direct probabilities on 1's next question.

| Price at 1 | Tags 0 or 3 | Tags 1 or 2 | Approval and a 1 or 2 per scheduled trial |
| ---: | ---: | ---: | ---: |
| 3.5 | .874946 | .855345 | .03411 |
| 4 | .848026 | .829029 | .04084 |
| 4.5 | .821935 | .803523 | .03204 |
| 5 | .796647 | .778801 | .02437 |

At 3.5 both endpoints have the same price. The neutral combination
$2p_{0,3}(1)-p_4(0)$, here indexed by home, recovers $g$. At 4.5
either excited tag gives $g$ directly. For every price the inferred
gap $Q-3.5+\log(p_{1,2}(Q)/g)/b$ is one. Gaps zero and two would
each miss by more than .045 in raw probability. These are native
probability calculations. The last column conditions on the supplied
questions and includes refusal losses. The free lottery need not
select those questions.

## What predicts a phase?

Use the separate blank comparison in Duet’s [return calibration](../RETURN_CALIBRATION.md).
Its first four signed means $X_j$ fix $A,B$ in
$X_{j+2}=AX_{j+1}-BX_j$. The principal angle
$\delta_D=\arccos(A/(2\sqrt B))=.1636271243$ concerns the ground
and upper alternatives. Thus the measured conversion
$\kappa=\delta_D/\log(d/g)$ is one to numerical precision.
The prediction for the excited triplet relative to ground is

$$
|\omega|=\kappa bE=.0625 .
$$

This uses no travelling triplet phase fit. It tests whether a common
conversion applies across transitions. Duet assigns the higher score
a negative relative phase on each ready answer. Reversing the phase
convention changes the sign. The external clock alone also allows
$2\pi n\pm\delta_D$. Adding a period before converting between gaps
generally changes the prediction even modulo a period. The small
principal branch is supplied by Duet. Waits have no phase and can change the
relative weights. Count the holder's ready answers through departure
and the next holder's only after arrival. Include turns in their
recorded order. A rigid raw sinusoid need not follow.

Changing only the triplet phase rule can preserve these admission
and payment readings. An upper hand can pay the same sum without
a triplet beat. A portable detector transition remains a possible
account of the measured rate. Independent rest energy, physical
proper time and a calibrated wavelength remain open.
