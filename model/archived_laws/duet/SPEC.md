# Duet's reciprocal comparison

**What an observer records.** Each participant receives the contact and
its orientation, the incoming and outgoing loads, signed seam readings,
reserve labels, local detector answers and the preceding events at the
participating homes. A local ready answer adds one tick, even when a
partner waits. An observer can also count questions, including waits.
It can match a payment to the receiving home by their shared event.
Whole-sphere execution order serves only to replay the calculation.

## One local rule

[Duet](candidate.py) implements the original `ExponentialRepair` on the
20-home sphere (L0). It uses [Chime's surface](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/sphere.py) and
[port operators](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py), [Unison's appointments](../unison/candidate.py)
and the [Loom layout](../../candidate_laws/unison_loom/reader.py) for the 30 neighbour
contacts, their port settings and 12 oriented pentagons.

A home has a load of 0, 1 or 2 and a portable five-level quantum system
called its hand. Its reserve $Q$ is counted in half units, with $Q\ge3$.
The five hand scores are $0,1,1,\gamma,\gamma$, where
$\gamma=(3+\sqrt5)/2$. At score $g$ the local store reads $B=Q-g$.
Each opportunity first applies a two-outcome measurement, diagonal in
these alternatives. The amplitudes are

$$
M_{\rm ready}(B)=\exp[(-1/2+i)\beta B],\qquad
M_{\rm wait}(B)=\sqrt{1-\exp(-\beta B)},\qquad \beta=1/16 .
$$

Squared magnitudes sum to one. Outcomes condition the hand. A ready
answer advances its relative phase by $-\beta(g_i-g_j)$ between scores
$i,j$. If anyone waits, those measurements stand and the proposed joint
action is skipped. Independently proposed load, face and reserve comparisons
have probabilities 0.65, 0.25 and 0.10. The address and then the available
orientation or payee are uniform. After release there is no steering.

* **Load.** Split the total as evenly as possible, with a fair choice for
  the odd unit. A gain $f$ at the lower numbered end changes the signed
  edge record $e$ to $e+f$. Store enough reserve to permit either outcome.
  If either would cross the floor the unequal comparison is refused.
  Equal loads stay equal. Opposite port turns use the recorded sign and
  angle $\pi/6$. A strict 0,2 repair applies a joint minus sign to the
  two upper doublets before the turns. A transfer exchanges the hands
  and carried prices with the recorded link phase. Each pays its own
  change of load cost and half the change of squared seam cost.
* **Face.** For the signed pentagon vector $c$, set $d=c^T e$ and
  $w=2|d|-5$. If $w>0$, subtract $\mathrm{sign}(d)c$ from the edge
  readings and credit $w$ to the chosen participant. Otherwise the
  face is stable.
* **Reserve.** Move half a unit along the chosen direction if the donor
  has it above the floor. Loads, hands and seam readings stay at their homes.

In ordinary use a newly received single undergoes a three-outcome work
measurement of strength 0.6 and a sharp phase measurement. The outcome
ray persists. The two-half experiment specifies an energy basis at the
strict preparation. No extra work meter operates on quiet contacts.
The recorded prices obey

$$
\sum_i [Q_i+(a_i-1)^2]+\sum_{e} e^2=\text{constant}.
$$

The code checks this sum in doubled integer units and checks that the
divergence of the edge readings equals the load change from the opening.
These are model units. Relating them to stress, proper time and a
calibrated 3+1D geometry requires independent comparisons.

## Evidence boundary

The [single preparation](openwave/row_04/pulse.json) begins with single
loads, zero seam readings and a supplied excess. The [two-half control](openwave/row_04/pair.json)
reaches single loads and stable faces by a strict repair before the paid
launch. Both use the upper doublet, a finite record per encounter and
previous-version union of neighbours' journals for delivery. The duration
of a run determines the storage required. The observer analyses use the
delivered answers. Conditional probabilities in a replay are audit data.

An alternative meter includes load cost and half the incident squared
seam cost in its exponent. A proposed coherent exchange also allows two
quiet hands to mix. Both change the experiment. The original law here
uses the complementary store alone and opposed turns on quiet contacts.
A metric inferred from rates under the alternative meter and two-marker
binding under the coherent extension require their own evidence.

[Local assessment](SCORECARD.md) · [Choice ledger](openwave/row_04/DESIGN.md)
