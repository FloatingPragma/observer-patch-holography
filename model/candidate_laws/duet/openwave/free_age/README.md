# A phase clock that travels with a sign

**Follow-ups.** The [free stop at 7](FREE_STOP.md) separates a clock
counting approvals from a clock counting every question without
scheduling a delay. The [stationary comparison](FREE_GAPS.md) recovers
three separate phase gaps from terminal reports. A [restored
payment](RETURNED.md) can leave a trace at a displaced single even
when the traveller gives the same final reading.

**Observer 1 can distinguish a travelling phase clock from one
that freezes when the sign leaves its first home.** On 6,144 free
releases, the best sampled phase step was 0.06135 radians per ready
answer. A separate [calibration](PRICE_CALIBRATION.md) predicts
0.06250. Starting from one sharp level, an ordinary accepted turn
creates the interference used for the comparison.

An alternative still fits those releases. Advance a little less on
*every* question, including waits. We varied the number of questions
at a second home in [a separate guided experiment](#varying-the-delay).
That measurement distinguishes the clocks.

These are observer records from simulated Duet on the complete L0
sphere. The final law remains open. A transported local oscillator
can explain the reading. The evidence leaves the physical rest mass
and the proper-time calibration unresolved.

## What the two homes can compare

**2a · Preparation and detection.** Start a double at 0, a vacancy at
1 and singles elsewhere, then exchange the two signs on alternate
launches. Set the hand at 0 to its sharp ground reading $e_0$, the
other hands to $e_4$. Put one extra reserve half at each of 0, 4 and
6 above the floor of three whole units. All seams are blank.

Use [ordinary proposals](../../candidate.py) until the two signs
cancel. Keep *every* start, including immediate cancellation, then
record each endpoint's first later question. With just three spare
halves, at most one unit seam can be open before cancellation.
Detours must unwind. A direct cancellation is always affordable
on return. The [termination argument](../calorimeter/ARRIVAL.md#why-the-route-cannot-give-away-the-order)
applies to both orientations and any hand preparation here because
readiness has a positive lower bound. All trials finish on 0–1.

At every transfer use the mark of the departing holder through the
shared comparison. Count the destination from its **next** question.
The old hand occupied it at arrival. A ready answer counts even when
a partner waits. Also keep every wait and the prices immediately
before each comparison. The shared events link the local records
without a clock for unrelated repairs.

At cancellation observer 1 reads the hand brought by the sign
starting at 0. The answers 0 and 3 identify its ground component,
and 1 and 2 distinguish two components with equal excited score.
The opposite hand remains in the upper pair of levels. Thus the
strict sign is unity and the two hands remain independent given
the earlier records. The separate noisy work answer carries no
further phase information once the tag is known. Summing over it
gives the three probabilities used below.

## A prediction from a different transition

1. [Match an ordinary transfer to a cancellation](PAYMENT.md).
   Nineteen travelled stops match the sign, edge, setting and
   incoming prices of separate free controls. The pair releases
   two work units after removing the common edge cost. Write
   $E=1$ for half this amount. An additive split $1+c,1-c$ has
   the same total for every history.
2. [Measure the price slope](PRICE_CALIBRATION.md) from the readiness
   of upper hands and the phase conversion from the separate
   ground-to-upper transition. With the small positive branch
   supplied, the forecast magnitude is $\kappa bE=0.0625$ radians
   per ready answer. The native input specifies the sign.
3. Test that prediction on a new transition starting in a sharp
   ground level. The gap and the conversion have independent
   checks. Applying the same conversion to the new transition and
   interpreting half the pair payment as the gap are hypotheses.
   No travelling phase is fitted to choose the forecast.

Recounting upper hands in the new sample gives $b=0.06305$ per
work unit. The [joint 99% interval](PAYMENT.md) for this slope is
[0.05599, 0.07032]. The clock and price measurements can be
dependent. The rate tests use the fixed forecast throughout.

## The unsteered records

The [archive](release.json.gz) contains 806,997 offers through
cancellation and 60,189 later offers through the endpoint checks.
The sign starting at 0 moved 7,786 times across 2,538 trials.
Its successive holders recorded 91,703 ready answers on 111,101
questions, with 51,579 ready marks away from home. The first
mixing turn occurred on 3,605 trials. Retain the other 2,539 as well.

The table gives log likelihood gains of the fixed ready-clock
prediction over the named alternatives, in nats. Positive favours
the prediction. The primary threshold was $\log 100$ against
disabled phase in the pooled sample. Each alternative preserves
the port turns and the amplitude changes on ready and wait.

| Alternative | Both signs | Double at 0 | Vacancy at 0 | Terminal tag given the prefix, both signs |
|---|---:|---:|---:|---:|
| No phase from ready answers | 241.18 | 117.92 | 123.26 | 223.45 |
| Reversed phase | 144.19 | 69.92 | 74.27 | 135.03 |
| Half rate | 86.65 | 34.67 | 51.99 | 78.26 |
| Double rate | 236.00 | 130.63 | 105.37 | 216.10 |
| Freeze the clock away from 0 | 186.43 | 88.67 | 97.76 | 172.25 |
| Advance only at turns | 201.12 | 100.84 | 100.28 | 187.04 |
| Advance at every question | 14.72 | 11.65 | 3.07 | 15.19 |
| Erase coherence between distinct scores | 313.28 | 166.08 | 147.19 | 297.37 |

The first three numeric columns include all the carrier’s ready
and wait answers and the terminal tag. The last column removes the
likelihood of the prefix, including the two final ready marks. It
is a decomposition of the same evidence. In particular the
vacancy sample alone misses 100:1 against advancing on every
question at the fixed rate.

The travelling trials contribute +242.61 nats against disabled
phase. The 3,606 trials without travel contribute **−1.43**.
Those are retrospective contributions to the full score.
The [old single flight](../FLIGHT_LIKELIHOOD.md) had neither a
terminal tag nor independent replicas. It still weakly favours
the disabled phase.

The [frequency inversion](METHOD.md) gives a numerical 99% set
[0.05536, 0.06762] for the rate $\omega$ when the excited components
advance by $-\omega$ on each ready answer. Allowing the rate away from 0 to vary while holding the
home rate at the prediction gives [0.05454, 0.06854]. Quoted
endpoints are rounded outward. No constant rescaling of the
turn-only or home-only counts fits at this threshold.

## Varying the delay

**Why a new test was necessary.** Although 0.0625 per question
loses on the free records, a rate of 0.05305 per question loses
just 1.13 nats. The surviving [range](alternative.json) is about
[0.04850, 0.05771]. The random number of waits between two mixing
turns determines how to separate the clocks.

On **2,048 additional guided trials**, use the same preparation.
Ask for three round trips between 0 and 4. Repeat every refused
offer and keep its answers. After the third leg the carrier is
at 4. Insert a uniformly chosen 20 to 100 questions of face 10
there, keeping all waits. After the sixth leg offer cancellation
at 0–1 using a fair setting, repeated until accepted. Count every
trial. This times a controlled delay on the same instrument, with
no claim that these routes are typical in free motion.

Of the 141,646 carrier questions, 120,537 were ready. The [guided
fit](guided.json) gives 0.06245 per ready answer with numerical
99% range [0.06091, 0.06399]. The best recalibrated question clock
gives 0.05358 per question and still loses more than **14.43 nats**
against the fixed ready prediction. This clears the preselected
$\log 100$ threshold over the whole range of constant question
rates modulo $2\pi$. A [separate finite test](WITNESS.md) isolates
the same difference using a reading taken before the phase detector.

## Paying and refunding a crossing

[Two different first turns](CROSSING.md) let each sign's next holder
distinguish the phase on a paid move from the phase on its refund.
On the specified finite branches the inferred steps on a hold, each
direction of travel and a quiet face at each home agree at 0.0625.
The [sampled records](CROSSING.md#how-much-can-the-samples-distinguish)
have less resolving power. In the guided panel omitting the tick on
every move loses 33.06 nats. Adding one on departure and removing it
on return survives both panels.

Even after all prices and links are restored, [the visited neighbour](NEXT_PASS.md)
is less likely to accept a new transfer. Its last tag predicts the change.
In the free sample this gives a separate check on 3,780 next answers.

## Which conclusions travel

**02 and 03.** On its first subsequent question after a 1 or 2 tag,
observer 1 tests the excited admission rate at a known price.
Of 739 such questions 626 were ready. The predicted unit gap gains
9.89 nats over a zero gap but only 3.66 over a two-unit gap.
The [99% range](analysis.json) from these answers alone is about
[0.42, 2.07] work units with the native price filter fixed.

Separating the launch signs gives a [check on clock asymmetry](PAYMENT.md#do-the-two-signs-beat-at-different-rates).
With the same filters and even with an unknown common scale, the guided
panel confines the rate difference divided by the sum to about
[−0.038, 0.033]. Equal rates survive. An energy offset invisible
to the phase survives too.

The motion, energy difference and phase are measurements on one
construction. The constant step is inferred **between** known
turns. Ordinary turns change the hand. A [raw return frequency](../FIRST_RETURN.md)
can depend on the route, and a [stationary hand](../CYCLE.md) can
also beat. This leaves a transported material clock and an ambiguous
individual energy share. The [rest-frequency theorem](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
requires a mass, a frame and a plane-wave phase law. Identifying
these with the recovered work, holder ticks and transported phase
would require independent inertial and proper-time comparisons.

**04, 08, 21 and 30.** The terminal measurement follows an identified
sign through motion and cancellation. It supplies no photon
multiplicities. A count of turns gives neither independently
measured displacement nor momentum. Massive dispersion, a common
limiting speed and the clock calibration between moving observers
remain open.

[Method, alternatives and reproduction](METHOD.md) · [Independent
replay](WITNESS.md#independent-check-on-the-unrestricted-releases).
