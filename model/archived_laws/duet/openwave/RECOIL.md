# Does an incoming phase bias the next direction?

For the later movements, see [all free return opportunities](velocity/HEADING.md)
and the [guided stationary comparison](velocity/AXIAL.md).

**Observer 6 can distinguish the two incoming phases by how often it
ticks. On its first tick after arrival the probability of sending the
sign back to 0 is .07456239 for either phase.** Each onward neighbour
has the same chance, even though returning refunds a unit and moving
on costs a unit. The chance of no transfer is .77631282. These are
conditional probabilities on the matched histories below.

[Executable](recoil.py) · [Receipt](recoil.json). From
reverse-engineering-reality run

~~~sh
.venv/bin/python -B -m model.candidate_laws.duet.openwave.recoil
~~~

## 1 · A prediction on any incoming history

Follow a lone double or vacancy. After a handoff to 6, wait for the
next ready answer at 6. Include questions of every kind, even when
another participant waits. Until that tick the sign stays at 6.

Of the proposals touching 6, the fraction asking a particular load
question with a particular setting is
\((0.65/60)/(11/80)=13/165\). [Duet](../candidate.py) asks 6 about
readiness before acting. Its probability is independent of the
setting. Given the preceding history the local hands give independent
readiness answers. For peer \(j\) write \(p_j\) for its ready
probability and \(A_j\) for whether both load alternatives clear the
reserve floor. Just before the tick the directional probabilities are

\[
 P(6\to j)=P(\text{accepted hold with }j)=\frac{13}{165}p_j A_j .
\]

One fair setting moves the sign and the other keeps it. Both face
the same affordability test. The holder's own ready probability
cancels upon conditioning. Thus even with **arbitrary earlier waits
and changing peers**, the count of accepted holds with each neighbour
predicts its transfer count in expectation. Average both sides over
the same stopped histories. This comparison needs no access to a
hidden hand. A residual excess of returns over accepted return-side
holds would contradict it. Different waiting times can still sample
different peer conditions.

## 2a · Matched test and controls

Begin with blank seams and one double at 0, singles elsewhere. Give
0 and 6 reserve 4 each, 15 and 16 reserve 3.5 each, the others 3.
Use \(e_4\) throughout except for the stated sender. Match the first
question of 0 and 6 to an accepted 0→6 load transfer, with work 3
and phase 4 at 0. Both endpoints now have 3.5. Repeat with a vacancy
and the reversed launch setting.

| Double's input at 0 | Ready on 6’s next question | Back to 0 | To 15 | To 16 |
|---|---:|---:|---:|---:|
| \((e_0+e_1)/\sqrt2\) | .841678 | .074562 | .074562 | .074562 |
| \((e_0-e_1)/\sqrt2\) | .819392 | .074562 | .074562 | .074562 |
| \(e_4\), no score beat | .946369 | .074562 | .074562 | .074562 |
| Plus input, phase 0 at 0 | .841678 | .068935 | .074562 | .074562 |
| Plus input, 16 at floor | .841678 | .074562 | .074562 | 0 |

Readiness is measured after launch before selecting later records.
The last three columns use the matched tick. In the first three
arms accepted holds contribute .223687, peer waits .025353 and
reserve or face questions .527273. All 27 settings touching 6 give
the same holder readiness within \(10^{-12}\) for each input.

The phase-0 group has identical prices, loads, seams and transported
hand. The native detector at 0 changes **its own** subsequent readiness
from .946369 to .874946, producing a directional preference. With 16
at the floor both settings there are refused when both answer ready.
These controls distinguish a peer response and a work constraint.

## 2b · Matching the clocks through any number of waits

After the scored tick require 6's next three questions to be load
questions with 0, 15 and 16 in that order. Keep both settings and
all replies. Through its marker each peer must have had only questions
also recorded at 6. This retrospective match lets observers verify
the peer histories. Marker probabilities depend only on addresses.

During waits at 6 the other answers are summed. Every wait blocks
the action. Each peer's diagonal readiness filters preserve its
mean score populations when both replies are kept. The executable
checks the heading after an explicit 0–6 wait at 6, averaging both
replies at 0. The same argument iterates.

For the matched probability, the chance that the next question
touching any of these four homes involves 6 is
\(\alpha=(11/80)/(7/20)\). At a sharp holder readiness \(r\), summing
over all waits gives \(\alpha r/[1-\alpha(1-r)]\). Average over the
arriving score weights and multiply by the launch and marker
probabilities. The plus double arm has probability \(2.80542\,10^{-6}\)
per opening. This selection affects the waiting distribution.
It leaves the tick's direction law intact.

The [phase signal](TRANSPORT_CLOCK.md) coexists with this null for a
direct bias on one tick. The three directions are contact addresses.
[P4](../../../candidate_laws/REQUIREMENTS.md#ports-current-and-matter) still needs a calibrated impulse,
recoil and dispersion of the same excitation. Later turns and
longer paths can retain other information. These readings do not
identify an inertial mass.
