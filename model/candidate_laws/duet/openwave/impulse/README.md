# Does the field change where the sign goes?

22 December 2026 · 1 and 2a · Duet L0 · OW-02, OW-03, OW-20 and OW-30

**Reversing the source changes the clock after arrival. With
ample reserve, the first direction barely changes.** Of 6,144
releases per orientation, exactly 2,033 in each first took the sign
from 0 to 1. On the very next question, 1 answered ready **1,495**
times after paying three units, **1,312** after a one-unit refund.
The equal arrival counts are a coincidence. A [finite bound](BOUND.md)
puts the change in each direction probability below 0.000000147
independently of the sample.

[Sample](sample.json) · [All releases](flights.json.gz) · [Reader](read.py)
· [Native replay](audit.json) · [Bound](bound.json)

**One more contact distinguishes the two histories even with equal
arrival prices.** In a [follow-up at 5](FURTHER.md) the sign arrives
709 times in 1,024 trials on one opening and never on the other.
Giving 5 one more reserve half lets it receive both.

## One identified traveller

Use the 20-home [law](../../SPEC.md). A load relative to one gives a
sign. Write $s$ for the source sign at 0, $-s$ for its opposite at 1,
and $t$ for the traveller starting at 6. Every other load is single.
All hands start on ray 4. Start with blank links. For each value of
$q$ set the reserves as follows, with every unlisted home at the floor 3.

| Stage | 0 | 1 | 4 | 6 |
|---|---:|---:|---:|---:|
| Opening | $q-1/2$ | $q$ | $q$ | $q+1/2$ |
| After the strict comparison at 0–1 | $q+1/2$ | $q$ | $q$ | $q+1/2$ |
| After 6→0 | $q$ | $q$ | $q$ | $q$ |

Require approval for the strict comparison at setting 0, then
approval of the moving setting from 6 to 0. Keep work 3 and phase
tag 4 on each newly received single. This is a selected preparation
before release. Its [native probability](audit.json) given the two
settings is .064212 at $q=9$ and .253963 at $q=3.5$ in both source
orientations. In the blank control omit the source pair and start on
the middle row with singles at 0 and 1. The injection criterion
stays the same.

The source pair has disappeared. Its record on 0–1 reads $-s$.
The traveller's arrival leaves $t$ on 0–6. This is a field left by
a known process, with no remaining source particle at 1. On each
subsequent trial score the **first move** of the same sign out of 0.
Keep every wait, payment, hold and detour during the free lottery.
The departure question belongs to 0's clock and records both parties'
answers. The question that follows on the new holder's list tests
the hand that came in. Count both ready and wait answers.

## Directions before payment

The two participants can add the losses in reserve at the crossing
to read its bill $C$. From an incoming signed edge $e$ the predicted
bill is $(e-t)^2-e^2$ because 0 is the lower address on every exit.
For destinations $(1,4,6)$ this gives $(1+2st,1,-1)$. Both choices
of an odd contact must be affordable even if the offer is a hold.

| Initial $q$ | $st$ | Releases | To 1 | To 4 | To 6 |
|---:|---:|---:|---:|---:|---:|
| 9 | +1 | 6,144 | 2,033 | 2,079 | 2,032 |
| 9 | −1 | 6,144 | 2,033 | 2,062 | 2,049 |
| 9 | 0 | 2,048 | 713 | 654 | 681 |
| 3.5 | +1 | 256 | 0 | 103 | 153 |
| 3.5 | −1 | 256 | 79 | 82 | 95 |
| 3.5 | 0 | 256 | 70 | 63 | 123 |

At the lower reserve, $C=3$ is unaffordable on every possible first
departure, even after arbitrary payments. At the higher reserve
the [proof](BOUND.md) bounds the entire effect on the first direction
and 0's clock counts through departure. It also gives a competing
preference for refunds which would violate the bound. The table tests
coarse consequences. It cannot resolve the small upper bound itself.

## Clock after payment

Let $Q$ be the **actual** reserve at 0 immediately before the move.
The other party need not have the same price. The traveller takes
$Q-C/2$ to its new home. No earlier action elsewhere can change this
price before its next question. Its upper doublet is preserved and
the new single left at 0 has a separate detector. Write
$d(Q)=\exp[(\gamma-Q)/16]$, with $\gamma=(3+\sqrt5)/2$.
The new holder's ready probability is therefore

$$
P(\mathrm{ready}\mid Q,C)=d(Q)\exp(C/32).
$$

For a crossing to 1, reversing $st$ from −1 to +1 multiplies that
probability by $\exp(1/8)=1.13315$ at the same starting price.
The [independent price calibration](../free_age/PRICE_CALIBRATION.md)
fixes the conversion. At a matched **arrival** price the two
probabilities are identical. Conditioning on the earlier price and
conditioning on the later price ask different questions.

| At 1 after release with $q=9$ | Ready | Total | Predicted ready | If every crossing cost one |
|---|---:|---:|---:|---:|
| Three units paid | 1,495 | 2,033 | 1,497.66 | 1,406.92 |
| One unit refunded | 1,312 | 2,033 | 1,322.26 | 1,407.54 |
| Blank control | 513 | 713 | 493.52 | 493.52 |

The [reader](read.py) adds the predicted probabilities at the
recorded prices. In the two signed arms they gain a combined
19.34 nats of log likelihood over the one-unit control. As a
separate check allow any common rate within each stratum of probe
sign $t$ and pre-move $Q$. Condition on the number of arrivals in
each arm and the total ready answers in that stratum. Under this
null the count ready in the three-unit arm is hypergeometric.
Convolve across strata. Of 4,066 arrivals, 4,064 have both arms
represented in their stratum. The prespecified one-sided upper
tail is $1.98\times10^{-10}$, computed numerically. Trials use
independent streams. No readiness answer at the destination was
used to select its arrival.

## What these records imply

* **Work and motion.** A four-unit work contrast is easy to see in
  the next clock reading. It does not imply a comparable initial
  acceleration. With little reserve it can change the accessible
  directions outright. On [separate archived approvals](BIAS.md)
  the price bias in the choice of move versus hold is tested directly.
  [Complete returns](WORD.md) can have different probabilities even
  though the whole debit has been refunded by the end.
* **Matter phase.** The upper hand used here is a price standard.
  A different preparation tests [which crossing phases are visible](AXIAL.md)
  and [separates one relative phase from three clock rates](GRADIENT.md).
  It does not transfer a wavelength to this upper hand.
* **Boundary.** This test supplies a cost, a displacement in the contact
  graph and a later local clock response. The [mass-shell identity](../../../../../Lean/Geometry/MassShellKinematics.lean#L52)
  assumes a mass and a frame. A calibrated momentum, a proper distance
  and a second prediction of kinetic energy are still missing. The
  [field experiment](../DEFLECTION.md) also requires an independent
  force scale and range. No electron mass, Coulomb strength or
  gravitational acceleration is inferred here.

## Reproduce

The [sampler](flights.py) starts at the checked release and draws
the exact marginal of all questions and ready answers up to the first
move, including the other homes. In this interval every hand stays
in the upper doublet. The only price updates before the move are
reserve transfers. The phases of the upper hands do not enter the
ready masks. The sampler draws the first subsequent bit directly from
its conditional law, summing over the intervening offers, setting
and the measurements on the new single. It records no time of flight
after departure.

Each [archive](flights.json.gz) group lists $2q,st$ and the trials.
Within a group, zero-based even indices start a positive traveller and
odd indices a negative one. Each trial contains the proposal list and
the subsequent ready bit. Each integer in the list is 32 times the
setting index plus the ready mask in actor order, first actor at the
low bit. The setting table uses load, face and reserve in that order,
then native address and choice. Seeds are `[202612220124, 2q, st+1, index]`.
The archive includes 1,005,591 proposals in 15,104 releases.

The [audit](audit.py) replays the first four trials in each group
with the full five-level instrument, checking 4,077 probabilities
before and through departure. It checks both next answers on one
possible reserve question, a continuation to stable faces, consent
on the remaining load sign and dissemination of all home lists. This
is a check of branch support and reconstruction on 24 histories,
independent of the frequency estimates. The tables use no scheduler
time or assumed delivery latency.

Run from the repository root with assertions enabled.

~~~sh
python -m model.candidate_laws.duet.openwave.impulse.flights
python -m model.candidate_laws.duet.openwave.impulse.read
python -m model.candidate_laws.duet.openwave.impulse.audit
python -m model.candidate_laws.duet.openwave.impulse.bound
~~~
