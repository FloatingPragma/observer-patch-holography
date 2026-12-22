# An incoming sign changes which neighbour gets paid

**Over repeated trials, a receiver can distinguish two phases
brought in from another home.** Home 1 sends a signed load to 0. The edge cost,
the clock answers and the sending detector readings agree. A later
half-unit payment favours different neighbours on the two launches.
Scoring just the first two questions and scoring the entire race
give opposite signs. The sender can even have no intervening
question before the payment.

[Calculation](paid_incoming.py) · [Receipt](paid_incoming.json) ·
[Duet](../SPEC.md). Reproduce with
`python -B -m model.candidate_laws.duet.openwave.paid_incoming`
from the repository root. These are finite probability calculations.

## 1 · Which sign and which work?

On L0 begin with blank edges. Put doubles at 1, 4 and 6 and
singles elsewhere. Repeat with all three doubles replaced by
vacancies. Write $s=+1,-1$ respectively. Set reserves at 1 and
0 to 4 and 3.5, all others to 3. Prepare $e_0$ at 4 and 6, a
score-one hand at 1 and $e_4$ elsewhere. These are supplied
preparations. The two phase settings at 1 are initially
$(e_1\pm e_2)/\sqrt2$. Dephasing either in this basis gives
the same equal mixture.

Match the first question of **both** 1 and 0. Require the load
setting carrying the sign from 1 to 0, two ready answers, work
label 3 and phase label 4 on the single received at 1. The
conditional weight of the setting among offers touching either
home is $6.5/125$. The answers multiply this by

$$
 e^{(\gamma-3.5)/16}\ e^{(1-4)/16}\ (11/15)\ \cos^2(\pi/12).
$$

The receipt probability is .027914030574 on both phases and both
signs. Before this event the ground hands at 4 and 6 cannot turn.
Their unequal contacts with other singles cannot afford the change,
and the passive filters preserve a sharp score. After it, 0 has
the sign, reserve 3.5 and the incoming vector turned by
$U_1(-s\pi/6)$ on the score-one plane, up to an overall phase.
Observer 1 has a single, reserve 3 and $e_4$. The seam is $s$.
It costs one unit squared, paid in halves by the two travelling
budgets. The extra half available at 0 was already in the opening
budget.

## 2a · Two ways to read the same free release

Start at that handoff. Keep all subsequent offers. Stop on the
first reserve payment by 0 or when the sign returns to 1. A
return refunds the edge cost. It is a different event from a
half-unit paid to 1. The other two neighbours have the same
load as 0. They can turn on their mutual comparisons with 0.
Their other load contacts remain blocked. One nonzero edge
cannot pay a face. These facts reduce the sum to the
[three lower hands](PAID_LAUNCH.md) until stopping. The axial
load setting returning the sign adds a stopping weight of
$6.5$ times the weight for a reserve payment to 1. The other
setting holds the sign and acts by its turn. Every trial ends
almost surely. About .706112 end in a refund.

For either test score +1 for paying 6 and −1 for paying 4.
Everything else, including a refund or a payment to 1, scores zero.
The table gives the **change of that mean between phases** per
matched handoff. The short test requires the next two questions
of 0 to be a quiet load with $k$ (either orientation, both ready)
then a payment to the same $k$. Every miss counts as zero.

| Incoming sign | Short test | All paths through first exit |
|---|---:|---:|
| Double | $+1.9380125\times10^{-6}$ | $-6.9853342\times10^{-9}$ |
| Vacancy | $+4.7386825\times10^{-6}$ | $-1.0317329\times10^{-8}$ |

Multiply by .027914030574 for a score per opening. These are
calculated probabilities, far smaller than ordinary sample errors.
For example the two side payments together have probability
about .1853 per handoff in the full test. At one million handoffs
per phase the standard error of their signed difference across
phases would be about .00061.

To check the short test write $g,m,d,r$ for the
[readiness factors](PAID_LAUNCH.md). Let $v$ be the arriving
hand. For $k=4,6$ the port $p$ is 5, 0 respectively. Put

$$
 u_k=|\langle e_0|U_p(\pi/6)|v\rangle|^2,\quad
 \tau=6(2-\sqrt3)/25,\qquad h=g+(m-g)\tau .
$$

Here $\tau$ is the probability weight turned out of the ground
level at the partner. Reversing the turn leaves both weights
unchanged. The short payment probability is

$$
 \frac{13}{82.5^2}(rmg)\ r[m+(g-m)u_k]\ h.
$$

Intervening proposals missing 0 only filter the partner without
changing its mean score populations. This expression agrees with
both actual orientations run through the native instrument. Changing
the sign also reverses the **incoming turn**. The size difference
between the two rows cannot identify a charge-dependent force.

### Keep a later question at the sender

In a second comparison count a side payment only if 1 had no
intervening question and the first question of 0 after payment
is also 1's next question. Require one fixed reserve direction,
$0\to1$, with both ready. Both are at the floor. The result is
an empty reserve answer. The side recipient could already have
passed on the half. The calculation ends any earlier branch
touching 1 and weights each side payment by the joint probability
of this later check. Its setting weighs $1/125$ and its two ready
effects are $d$ and 0's floor effect on the filtered hand.

| Sign | Change in $\Pr(6\mid\text{later check})$ | Change in signed receipts per opening |
|---|---:|---:|
| Double | $+5.66876\times10^{-7}$ | $+3.6855\times10^{-12}$ |
| Vacancy | $+1.38544\times10^{-6}$ | $+9.0074\times10^{-12}$ |

The complete check is rare, about $3.25\times10^{-6}$ per
opening. It selects different fractions on the two phases. For
the erased control mix the unnormalized counts **before** dividing.
The direct settings and replies at 1 agree. The comparison omits
predecessor references, imported journals and 0's intervening counts.

A [separate preparation](../test_duet.py) also matches the
acceptance rate. In the arriving Bloch frame take the normalized
cross product of the mean tick response and the total later-check
response. Prepare the two antipodes at 1 by undoing the incoming
turn. This changes the populations within the degenerate plane.
The mean ticks through exit, refund probability and probability
of paying 1 agree. Both arms now accept .0001164559131 per
handoff. The two conditional differences are still
$+7.962\times10^{-7}$ and $+3.314\times10^{-7}$ respectively.
The mean question counts differ.

## 2b · What if even the sequence of ticks agrees?

There is a short exact comparison using only phase changes.
On the next three questions touching **either** 0 or 1 require

1. a quiet load with 0 and $k=4$ or 6 at one fixed orientation,
2. a reserve payment by 0 to $j=4$ or 6, allowing **both** choices
   of $j$ for each $k$,
3. the empty reserve check at 0 and 1 above.

Require all answers ready. From the handoff 0 has three further
ticks and 1 has one. Form a table with rows $k$ and columns $j$.
For either fixed orientation its probability per handoff is

$$
 T_{kj}=\frac{6.5}{125^3}(rmg)\ r[g^2 u_k+m^2(1-u_k)]\ d
 \begin{cases}h&j=k,\\g&j\ne k.\end{cases}
$$

The square comes from two successive ready answers at 0 at
different prices. If the payee differs from the earlier contact,
it still has sharp ground score. Other offers missing both 0 and
1 leave the formula unchanged after summing their answers.

Choose the input pair at 1 to be $(e_1\pm z e_2)/\sqrt2$.
Write $u_4+u_6$ as the expectation of a two-dimensional operator
$A$ on the **input** plane by composing the two port rows with
the incoming turn. Set $x=\mathrm{tr}(AX)$ and $y=\mathrm{tr}(AY)$,
then choose $z=(-y+ix)/\sqrt{x^2+y^2}$. This holds the sum fixed
exactly. The two port rows have equal squared norm $\tau$, so
flipping the phase exchanges $u_4$ and $u_6$. Thus the full table
rotates by 180 degrees and its total is unchanged.

| Sign | $z$ (rounded) | Total per handoff | Change of conditional probability of paying 6 |
|---|---|---:|---:|
| Double | $.969570+.244814i$ | $.00000575793712$ | $+1.9624153\times10^{-6}$ |
| Vacancy | $.999583+.028879i$ | $.00000575793712$ | $+4.9468828\times10^{-6}$ |

The [crossed-payee test](../test_duet.py) evaluates all 32
branches and checks the formula. From the repository root run
`python -m pytest model/archived_laws/duet/test_duet.py -k test_paid_`
to include both additional controls.

**Keep the earlier address.** Within either row of that table,
the probability of paying the earlier partner is always
$h/(g+h)=.501034728524$. Its dependence on the input phase
vanishes. Erasing the earlier address hides a small preference
for the partner just turned. Identical direct ticks alone do
not remove that preference.

### Why the cancellation extends to every first exit

Fix the sign and a finite direct record $H$ of 0 after arrival
through the question just before exit. Retain all its settings,
orientations, local replies and which turns executed. For any
compatible outside history, its probability factors into

* the product of 0's reply probabilities given the input and $H$,
* the offer probabilities and all other reply probabilities.

The first factor is common to all such histories. The second is
independent of the input at fixed $H$. Until exit every successful
turn acts separately at the two ends, each wait applies a local
filter, and no hand or price moves. The other participants can
react to the recorded outcomes but never read 0's hand directly.
This proves the factorization by induction from the product
preparation. Summing over unrecorded outside questions preserves
it. The law uses no subsequent feedback from imported journals.

At exit the ready probability of 0 is one further common factor.
Write $a_k(H)$ for the mean ready probability of partner $k$ at
the next question given its address, including the unobserved
intervening offers. The conditional odds of payment to 4, payment
to 6, payment to 1 and refund at this question are therefore

$$
 a_4(H) : a_6(H) : d : 6.5d.
$$

These odds contain no further launch dependence. In particular
the absolute signed preference conditional on a side payment
cannot exceed $(m-g)/(m+g)=\tanh(1/32)$. The same argument
without the refund applies to the [single loads](PAID_LAUNCH.md).
The law can change the distribution of earlier records and
thereby predict a real directional payment. A direct impulse
depending on phase at fixed earlier record is unnecessary.

The [encounter tests](../../../candidate_laws/REQUIREMENTS.md#one-encounter)
still need independent readout data and calibration. This calculation
predicts a paid response to a transported phase. It supplies no
independent momentum, [mechanical recoil](RECOIL.md), field energy
or [common energy scale](STOP_ENERGY.md). The two paid directions
are contacts on L0. No spatial angle or flight speed has been inferred.
