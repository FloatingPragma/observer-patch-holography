# Two listeners can predict a phase label without a travelling phase

**Observers 2 and 5 witness two replies by home 1 after a cancellation.
Both replies are ready with probability .785709 when home 0 saw phase
label 0 and .880536 when it saw label 3.** No payment to a listener
is required. Reveal one earlier result at 1 and the difference disappears
for every later comparison.

[Calculation](listeners.py) · [Receipt and example records](listeners.json).
From reverse-engineering-reality run

~~~sh
python -m model.candidate_laws.duet.openwave.listeners
~~~

These are conditional probabilities from the [original instrument](../SPEC.md),
checked to \(10^{-12}\). No new frequency sample enters the test.

## 2a · What each listener reads

Use the [strict comparison](STRICT.md) with \(X\) at 0. Initially 0
is vacant and 1 double. All other loads are single, all reserves 3,
all seams blank and all other hands upper \(e_4\). The two supplied
coherent inputs compensate for the axial turn and readiness filters
as in [the preparation](strict.py). Match the first question of both
0 and 1 to the accepted setting-1 load repair between them. They
each record tick 1 and reserve 3.5. Sum their work labels. Write
\(X=+1,-1\) for phase 0, 3 respectively at 0. At 1 write \(Z=+1\)
for either label 0 or 3 and \(Z=-1\) for label 4.

Take the next two questions of 0 and 1 to be faces 0 and 5, in
either order. Keep every payee and every ready or wait answer.
Both faces are stable. In the matched histories only 0 and 1 have
surplus, and neither can pay before these questions.

| Listener | Shared face participants | What the listener scores |
|---|---|---|
| 2 | 0, 1, 2, 3, 4 | \(Y_2=1\) when 1 answers ready on face 0 |
| 5 | 0, 1, 5, 6, 15 | \(Y_5=1\) when 1 answers ready on face 5 |

Each sees its own reply too. A ready reply adds one tick at that
home. Either listener's **own** ready probability is .976410 for both
values of \(X\), even after earlier questions elsewhere. Its hand
stays upper and its reserve stays 3. The listeners can later match
their questions to the source through [shared records](HISTORIES.md).
One example has 2 seeing a tick at 1 and 5 seeing a wait at 1.
Home 1 reads tick 2 on both records. Neither listener needs a common
clock or a copy of \(X\) to record \(Y\).

## 1 · The control that explains the signal

| Earlier result | Either \(Y\) ready | Both ready |
|---|---:|---:|
| \(X=+1\) | .883562 | .785709 |
| \(X=-1\) | .937752 | .880536 |
| \(Z=+1\), either \(X\) | .874946 | .770631 |
| \(Z=-1\), either \(X\) | .946369 | .895614 |

The [neutral calibration](PAIR_ENERGY.md) gives ground and upper ready
probabilities \(p=.803523\) and \(q=.946369\) at reserve 3.5. After
\(Z=+1\), the hand at 1 has equal weights on the ground and an upper
ray. After \(Z=-1\), it is entirely upper. The two questions use
diagonal filters and allow no turn. Thus \(Z=+1\) predicts a half
mixture of **two draws at \(p\)** and **two draws at \(q\)**. The
first reply updates the relative weights. Squaring the average
probability would give the wrong coincidence rate.

With the measured strict contrast \(\eta=.7587221\),
\(P(Z=+1\mid X)=(1+\eta X)/2\). This predicts both replies using
weight \((1+\eta X)/4\) on the two draws at \(p\). The calculation
checks the four joint outcomes against native branches. Sharp projection
after the noisy work reading makes later predictions independent of
the work answer once the two tags are fixed. Other participants'
answers sum to one because they cannot change these filters or prices.

Complementing both loads and the strict setting preserves the table.
Dephasing the preparation or algebraically deleting the joint sign
removes the conditional difference. Both controls predict .833123
for the coincidence at either \(X\).

## 2b · Matching probability and separate contacts

The probability of touching 0 or 1 is \(5/24\). The specified initial
load offer contributes \(13/1200\), each face \(1/48\). Divide each by
\(5/24\) and count both orders. The setting weight is \(13/12500\).
Including initial readiness gives **.0008362412 per opening**.

There is a second match with no listener at a common event with 0.
Require 1's next two questions to be directed reserve offers **2→1**
and **5→1**, each the donor's first question. Both donors are empty
above the floor. Keep waits and failed payments. For each comparison
divide its proposal probability by the chance of touching any home
with a pending record, including both donors from opening. The two
orders together have weight \(13/4396875\), or **.00000237737** with
initial readiness. The table is unchanged. The receipt also scores
\(XY_2Y_5\) per opening with zero on every miss. These questions share
a participant. They supply neither two independent detections nor a
travel time.

## Why the fine distinction stays invisible

Once the final pair cancels into all singles, no load changes again.
Every subsequent question applies local diagonal filters. An accepted
load comparison adds quiet turns within the triplet T and doublet D.
No exchange, link or sharp phase reading occurs. The filters are
scalar on D. For each local density matrix \(\rho\) it suffices to keep

\[
  \big(P_T\rho P_T,\ \mathrm{tr}(P_D\rho)\big).
\]

These two quantities determine both reply probabilities and update
within the same description after normalization. A quiet turn conjugates
the first entry and leaves the second fixed. On the product openings
here, conditioning on each complete record keeps the hands factorized,
including after both strict projections. The classical ledger determines
all remaining actions from the recorded answers and settings.

Labels 0 and 3 have identical reduced entries at every home. With the
same ledger, coarse tags and remaining preparations, induction gives
identical probabilities for **every later word**, hence for sums of
words and stops based on those later records. Delivering the original
fine label can of course reveal it. This proof concerns new detector
answers. It complements the [coarse comparison](BACKREACTION.md)
and the [payment test](CIRCULATION.md). The common cause here accounts
for the later correlation. Other triplet responses, classical admission
signals and collective wave tests remain open. No transverse radiation
or physical propagation speed follows.
