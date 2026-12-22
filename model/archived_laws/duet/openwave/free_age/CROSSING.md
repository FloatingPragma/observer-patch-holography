# Does a payment change the travelling clock?

22 December 2026 · Duet L0 · 2a · OW-02, OW-03, OW-21 and OW-30

**The next holder's ordinary ready answer can reveal a phase change on
a single crossing.** Even when the sign returns and gets back everything
it paid, a phase change at departure and an opposite change on return
can leave a trace. With Duet's port settings fixed, five separately
inferred phase steps agree at $1/16$ radian. This is a calculation of
conditional probabilities on short histories of the law. The available
samples constrain some combinations much better than others.

[Short branches](resolve.json) · [Reader](resolve.py) · [Sampled bounds](crossing.json)
· [Likelihood calculation](crossing.py) · [Opening and clocks](README.md)

## Five readings without a terminal phase measurement

Start with the ground hand at 0, an opposite pair at 0 and 1, spare halves
at 0, 4 and 6, blank edges and the other hands on ray 4. Repeat for each
choice of sign at 0. Keep the signs separate. In the comparisons below
each specified actor answers ready. Each transfer leaves work 3 and
tag 4 on the single left behind. The sign itself escapes that detector.
The tick entering the turn belongs to the holder just before the turn.

| Final action | Two earlier preparations | Where to read the next ready answer |
|---|---|---|
| Hold on 0–4 | Hold on 0–6 or hold on 0–4 | 0 |
| Pay one unit and go 0→4 | Hold on 0–6 or hold on 0–4 | 4 |
| Refund one unit and return 4→0 | Go 0→4 directly or hold on 0–6 first and then go 0→4 | 0 |

Insert zero, one or two stable face questions immediately before the
final action. Use face 5 when the holder is 0 and face 10 when it is 4.
These tick the current holder at prices 3.5 and 3 respectively.
Read that sign's new holder on its very next question, counting either
answer at every setting. Its ready probability is independent of that
setting. No strict comparison or later phase tag is used.

For example, after a hold on 0–6 and a trip to 4 and back with no
intervening face, observer 0 has the following predicted ready rates
for a double. Apply the extra step to the score-one components just
before the turn. A positive step $x$ means multiplication by $e^{-ix}$.

| Extra on outward leg | Extra on return | Ready probability at 0 |
|---:|---:|---:|
| 0 | 0 | .816319685 |
| +1/16 | −1/16 | .816599853 |
| +1/16 | +1/16 | .817106180 |

The changes are small. The probability of a particular specified prefix,
including proposal addresses and responses, ranges from about
$3.1\times10^{-12}$ to $6.8\times10^{-5}$ in the native examples.
These are finite branch predictions. The selection of records by
participants' matching lists can also admit intervening unrelated offers.

## Inverting the ready probabilities

The [sharp calibration](resolve.json) asks 0 its first question on each
of the three lower rays at both prices. Denote the ready probabilities
on ground and either excited ray by $p_0,p_1$. They are .829029 and
.882497 at the floor, .803523 and .855345 at 3.5. Their ratios give the
same attenuation $\delta=\sqrt{p_0/p_1}$ at both prices. For a next
ready probability $r$ use the corresponding **outgoing** price to
obtain the ground weight $g=(p_1-r)/(p_1-p_0)$. This step needs
the diagonal response, with equal readings on the excited plane.

Write $v$ for the prepared triplet, $U$ for the calibrated last turn
and $k$ for the number of inserted face questions. Up to common scale
the ground output is $a+b e^{-i\theta}$ with

$$
a=U_{00}\delta^{k+1}v_0,\qquad
b=\sum_{j=1,2}U_{0j}v_j,\qquad
N=\delta^{2(k+1)}|v_0|^2+|v_1|^2+|v_2|^2.
$$

Here $\theta$ contains the phase of the final action and the phases
of the inserted faces. Each preparation gives a linear equation

$$
Ng-|a|^2-|b|^2=
\operatorname{Re}(2\bar a b)\cos\theta+
\operatorname{Im}(2\bar a b)\sin\theta .
$$

The two rows are independent for each comparison. The native matrices
have absolute determinant above .0078 and condition number below 2.21
in this normalization. Converting a small error on a ready probability
into a ground weight still amplifies it by about nineteen.

1. A first hold acts on a sharp ground ray. The two ports prepare
   different known mixtures without any initial relative phase.
   With $k=0$ recover the steps for a hold and an outward move.
2. Use the recovered outward step to propagate the two preparations
   for the refund. This gives the return step without imposing any
   relation between the two directions.
3. Subtract the zero-face result from the one-face result on holds
   and refunds to get the two local face steps. Predict the extension
   to outward departures and **all** two-face tests.

All steps are modulo $2\pi$. The inversion uses the measured sharp
probabilities and given port turns. It never needs the proposed phase
step as an input. The calculated angles agree with $1/16$ to
$10^{-11}$ radian for each sign. As a sensitivity control add offsets
of −.11, +.17, −.21, +.12 and −.18 radians respectively to hold,
outward, return, face at 0 and face at 4. The same inversion recovers
all five modified angles, including the three sign reversals.

The comparison assumes a fixed phase step for each tested class,
a common phase on the excited plane, the specified sharp preparations
and the same port maps. A change of frame at a home must transform
the incoming and outgoing maps together. Inserting a relative phase
on just one side of each turn generally changes the readings because
the turn mixes scores. On a single trip a recalibrated port can
imitate the effect. The native scalar link phase on this triplet
cancels in probabilities. This test gives no electric coupling.

## How much can the samples distinguish?

Use the original [free and guided archives](METHOD.md) in full. Track
the sign that starts at 0. Read the signed cost at each of its moves
from the sum of incoming prices minus outgoing prices. The costs
alternate +1 and −1 on this opening. Apply an extra relative phase
step just before the port turn, after readiness. Hold all other steps
at their calibrated value. Each line below varies one parameter $x$
in radians. Histories insensitive to $x$ have likelihood ratio one.

| Extra step on outward and return moves | Free, 6,144 | Guided, 2,048 |
|---|---:|---:|
| $x,x$ | [−.0707, .0562] | [−.0223, .0255] |
| $x,-x$ | [−.1347, .2484] | [−.3320, .2910] |
| $x,0$ | [−.1290, .1239] | [−.0480, .0549] |
| $0,x$ | [−.1375, .0928] | [−.0415, .0476] |

These are numerical 99% sets rounded outward for each fixed family
separately. Use the [same inversion](METHOD.md) against $x=0$.
Insert one power of $e^{-ix}$ on the excited pair for a positive
coefficient, on ground for a negative coefficient after removing
a common phase. The search covers a full period centred at $-1/16$.

Skipping every crossing tick loses 3.47 nats on free records, short
of the $\log 100$ threshold. It loses 33.06 nats on guided records.
Even skipping half that tick loses 8.75 nats in the guided arm.
But adding a tick when paying and removing it on refund still fits
both panels. Comparing just the common step would have missed this
ambiguity.

These results establish separate phase predictions for work paid,
work recovered, holds and quiet exposures on this preparation.
The uncontrolled return frequency can still [depend on the route](../FIRST_RETURN.md).
A local hand carried between homes still fits. Identifying physical
rest energy, proper time, momentum and wavelength remains open.

## Reproduce

From the repository root with assertions enabled run

~~~sh
python -m model.candidate_laws.duet.openwave.free_age.resolve
python -m model.candidate_laws.duet.openwave.free_age.crossing
~~~
