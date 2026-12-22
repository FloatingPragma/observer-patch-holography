# Can a faster refund tell us the work of a move?

**The same one-unit cost can make the reverse move look faster or
slower.** At observer 0 the detector reading on the new single tells
which. After correcting for that single's independently calibrated
response, the two rates recover the recorded one-unit payment. They
leave no extra kinetic work on this comparison.

This is a calculation on [Duet](../SPEC.md), a candidate on the
20-home sphere. The final repair law remains open.
[Executable](reverse_rate.py) · [Receipt](reverse_rate.json).
From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.reverse_rate
~~~

## 2a · The first questions at 0 and 6

Start with a lone double or vacancy at 0, blank edges, reserve 3.5
at 0 and 6 and 3 elsewhere. The signed load cannot cancel. Prepare
0 with either $(e_0+e_1)/\sqrt2$ or $(e_0-e_1)/\sqrt2$. The other
hands start at $e_4$.

Score a hit when the next questions of 0 and 6 are the same event
and the sign moves to the other home. Score zero on every other
outcome, including a wait, a hold and different next questions.
Use two numbers.

* $P$ is the hit probability per start.
* $L$ is the hit probability given a ready answer on the holder's
  first question of any kind. Every hit includes that answer. Divide
  $P$ by the fraction of starts with it.

Use these rules at opening. Then use them afresh after a hit that
gave work label 3 and phase label 4, 0 or 3 on the new single at 0.
At this second start 6 is the holder. The paid reserve cost was
one for all three labels. Work label 3 is a noisy hand reading.
The two reserve debits measure the payment.

| Start | $P$, double with plus input | $P$, double with minus input | $L$, either input and either sign |
|---|---:|---:|---:|
| Opening | .04081742 | .04081742 | .04921118 |
| After label 4 | .04409131 | .04292390 | .05077331 |
| After 0 or 3 | .04076371 | .03968440 | .04694141 |

The phase change of the travelling hand affects $P$. It cancels
from $L$. Changing only the label of the single left behind switches
whether $L$ increases or decreases. The [recoil comparison](RECOIL.md)
uses a different rule that allows earlier waits by the holder. Here a
wait on the first question remains a miss in $P$ and ends that trial.

**Selection.** The opening row includes every opening. The next rows
use the observed launch tag to define a new trial before either next
question. Per opening, launch with label 4 has probability .02848186,
and each of 0 and 3 has probability .00072546. The last two rows keep
all later answers. Restricting the opening row itself to successful
tagged launches would force the forward hit.

## 1 · Where the rate difference comes from

Consider a fresh comparison of a sign at $i$ with a single at $j$.
Write $p_i,p_j$ for readiness on the respective next questions.
These probabilities are independent of the question setting.
Use a specified history with the product preparations of Duet.
The moving and holding choices must both be affordable. At 0–6
the probability of a particular load setting at the first proposal
touching either end is

$$
v=\frac{.65/60}{5/24}=\frac{13}{250}.
$$

Proposals touching neither end leave this comparison unchanged.
Joint readiness gives $P=vp_i p_j$ and $L=vp_j$.
The executable checks both settings and all readiness masks. It
also sums the full work and phase instrument for the moving choice.

On an accepted move let $C$ be the change in squared edge reading.
Both carried prices lose $C/2$. In particular $Q'_i=Q_j-C/2$.
The inverse move is affordable immediately because it restores
the original prices. Write $g_h=p_h\exp(\beta Q_h)$ for the
price-corrected readiness response. The reverse comparison on
the new record has $L'=vp'_i$. Hence

$$
\frac{1}{\beta}\log\frac{L'}{L}
=\frac C2+\frac{1}{\beta}\log\frac{g'_i}{g_j}.
$$

For $P$ the corresponding expression is $C$ plus
$\beta^{-1}\log(g'_i g'_j/(g_i g_j))$.
The factor of two comes from the two ends paying equal shares.

**A check on longer routes.** The expression for $L$ is the change
of $\beta^{-1}\sum_{\text{singles }h}\log p_h$ across this move.
One single leaves $j$ and another appears at $i$. Nothing else
changes in the sum. For $P$ take the sum over all homes instead.
Thus across consecutive moves the terms telescope. If the
single-home responses all return, the total log ratio for $L$
vanishes even if the travelling response has changed. Intervening
holds, waits, payments or other repairs can change these responses
and must be accounted for separately.

These identities compare fresh local intensities at the two ends
of each recorded move. Reversing a payment need not reverse the
hand, the detector outcomes or the records. The identities give
no ratio for the probabilities of entire histories run in opposite
orders, and no equilibrium or detailed balance claim.

## 2a · Predict the held payment and complete a trip

Set the price slope $\beta=1/16$ from the [neutral comparison](PAIR_ENERGY.md)
at prices 3 and 4. Independently read sharp ground and upper readiness
at 3 as $p=.82902912$ and $d=.97640983$. Label 4 leaves an upper
hand. Labels 0 and 3 leave equal ground and upper populations. Thus
the independent prediction for $g'_0/g_6$ is 1 or $(p+d)/(2d)$.
Withhold the edge and reserve changes when inferring the payment.

| Label | $\log(L'/L)/\beta$ | Single's contribution | Twice the remainder | Recorded payment |
|---|---:|---:|---:|---:|
| 4 | .500000 | 0 | 1 | 1 |
| 0 or 3 | −.755529 | −1.255529 | 1 | 1 |

Complete the trip on a refund giving work 3 and phase 4 at 6.
For the plus double the entire selected trip occurs with probability
.00087628 through label 4 and .000000569 through each other label.
Both homes add two ticks and recover both starting prices and the
blank edge. A fresh $L$ is again .04921118. The corresponding $P$
is now .04188136 because the traveller's readiness has changed.

## 2b · Which home waited at fixed scalar yield?

Use two further preparations. Supply the first input so that it
arrives at 6 in $(e_0+e_3)/\sqrt2$. The calculation applies the
inverse of the known launch turn and ready filter to prepare that
ray. Select label 4 at 0. In the second preparation start the
traveller in $e_4$ and select label 0. Both launches again require
work 3. This choice deliberately interchanges the two readiness
probabilities .97640983 and .90271947.

After either launch, $P=.04583406$. Given that the next questions
of 0 and 6 coincide on a load setting, the probabilities for zero,
one and two waits are **.88142416, .11628097 and .00229486** in
both cases. Keep the scalar answer of exactly one wait. The chance
that 0 supplied it changes from **.18313666 to .81686334**.
It is $(1-p_0)p_6$ divided by the one-wait probability. An
exchangeable assignment of the waiting home would give one half.
The shared event identifies who waited without aligning any other
ticks. The agreement of scalar yields starts after preparation.
Including launch, the one-wait events occur with probabilities
.00036168 and .00001001 per opening.

The calculations compare native probabilities to $10^{-12}$.
No sampling precision or physical range is inferred.
For **OW-02, OW-21 and OW-30** these local rates identify a
material response and the expected edge payment. They still admit
a clock tied to the hand. [P4](../../../candidate_laws/REQUIREMENTS.md) needs
independent momenta, kinetic work after the field share and a
wavelength on that same mode. Comparing boosted frames also
requires calibrated clocks, ranges and signal speed.
