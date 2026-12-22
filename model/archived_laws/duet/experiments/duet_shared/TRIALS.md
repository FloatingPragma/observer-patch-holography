# Clock and transfer records on the complete Level 0 sphere

The [Duet Shared law](README.md) changes one comparison in
[Duet](../../README.md). Both candidates run in Python. The
final law remains open. These are fresh releases of the two rules.
They use no Collider archive or simulated cosmological clock.

## 1 · What was run

Each release starts with one vacancy or double at home 0, singles
elsewhere and blank edges. The ordinary lottery chooses all offers
and payees. Every participant measures readiness on each question.
No appointment, phase tag or successful move is forced.
The lone sign persists because the total differs from the number
of homes by one and the allowed splits preserve one exception.
These are finite histories of that sector. There is no assumption
of global settlement, spatial localization or a particle species.
Home reports have to be collected for comparison. No delay for
that collection is measured.

All trials use the Duet executable at OPH revision
`e07252c9a47b4ac9bd445a00a8dc09f96dcee912`
or the local variant shown here. The scripts save both endpoints,
all five participants at a face, answers, prices and transfers.
The independent replay draws the addresses again, tests a logarithmic
threshold, applies the diagonal filters directly and checks the end
of each release. It shares the original mesh, action code and
receiving meters. The [clock reader](read.py) uses the matched lists.
Only replay uses the ordering between disjoint comparisons.

## 2a · Recovering a reserve change

In [the first question test](blind.py) there are 16,384 starts per
law and setting. The two signs alternate. Use the upper ray 4 at 0,
1 and 15 with 12, 14 and 14 spare halves respectively. The other
spectators use upper ray 4 with 12 halves. At 6 use one of two inputs.

* One spare half and the ground hand.
* Six spare halves and a superposition on levels 0 and 4. Set
  the upper weight to $(\exp(2.5/16)-1)/(\exp(\gamma/16)-1)$.

This matches the probability of a tick at 6 to $\exp(-3.5/16)$.
An individual first tick at that home has exactly the same law in
the two settings. The match is a designed control. The supplied
change is in spendable reserve. The hand changes too.

Stop on the first question touching 0 or 6. Keep the two calibration
samples separate. Use the first question of 0 if it is also the first
at 1 and excludes 6. Use the first of 6 if it is also the first at
15 and excludes 0. Keep all answers on those questions, including
waits. Earlier contacts elsewhere can disqualify a reference.
No trial is replaced. A and B below denote the one and six halves.

| Law | Setting | 0 and 1 matched | Both ready | 6 and 15 matched | Both ready |
| --- | --- | ---: | ---: | ---: | ---: |
| Duet | A | 2667 | 1120 | 2633 | 1299 |
| Duet | B | 2688 | 1185 | 2635 | 1283 |
| Duet Shared | A | 2722 | 1690 | 2707 | 1429 |
| Duet Shared | B | 2717 | 1672 | 2673 | 1628 |

[The calibration](calibrate.py) uses the ratio $a=p/r$ in the
[derivation](README.md). With $N$ matches and $Y$ reference
ticks the estimated variances are $p(1-p)/N$ and $r(1-r)/Y$.
The first order covariance is $r(1-r)/N$ since the subset belongs
to the same sample. Propagate both errors and this covariance
through the log ratio, adding the two independent arm variances.
For a conservative check use [two-sided binomial intervals](confidence.py)
on the four probabilities, conditional on their trial counts.
Allow .0125 noncoverage per interval. Take extreme ratios and logs.
The resulting 95% intervals per law are $[-3.78,3.47]$ on Duet
and $[1.95,7.62]$ on Duet Shared. This checks only this reader.

### Does the prediction transfer to a different contact?

The held sample starts with a shared 0–6 load question on the
moving ballot. These starts are disjoint from both calibration
samples. All are funded. The conditional forecast uses only a ready
answer at 0. Multiply this forecast by the calibrated tick probability
at 0 for the prediction on all moving offers. The two independent
clocks supply the forecast before the held contact is scored.

| Law | Setting | Offers | 0 ready | Transfers | Conditional forecast | Conditional reading | Per offer forecast | Per offer reading |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Duet | A | 880 | 609 | 499 | .799 | .819 ± .016 | .542 | .567 |
| Duet | B | 831 | 568 | 455 | .796 | .801 ± .017 | .539 | .548 |
| Duet Shared | A | 834 | 559 | 455 | .821 | .814 ± .016 | .558 | .546 |
| Duet Shared | B | 889 | 608 | 590 | .973 | .970 ± .007 | .650 | .664 |

The ± entries are sampling standard errors of the held frequencies.
Approximate 95% bands for the four conditional forecasts in table
order are [.775,.822], [.774,.819], [.800,.842] and [.964,.981].
The forecast is a minimum of two estimates. Simultaneous normal
intervals for both inputs allow a tie. A reader using only the single
rate at 6 predicts .786 and .802 on the two Duet Shared settings.

## 2b · Following a sign through twelve of its ticks

In [the free flights](flight.py) the sign has either upper ray 4 or
Duet's opening hand. Every other home has upper ray 4. Initially
each home has 12 spare halves. Raise all holdings to 32 or raise
only 6. Include waits. A ready answer of the current holder
counts one tick, including the answer on which it transfers.
Continue to the next question of the receiving home. The readout
ends at the twelfth tick. Keep the first answer of 13 even if this
requires extra proposals. The ordinary and raised samples use
192 starts per sign and hand. A repeat on Duet Shared uses 384.
The change at 6 alone uses 96 per sign and hand.

| Law | Holdings | Starts | First ticks at 13 | Mean holder questions | Mean moves | Reach past a neighbour | Return to 0 | Away ticks ≥ home ticks |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Duet | Ordinary | 768 | 501 | 18.21 | 1.924 | 308 | 161 | 69 |
| Duet | Raised | 768 | 269 | 34.51 | 1.027 | 148 | 62 | 30 |
| Duet Shared | Ordinary | 768 | 503 | 17.94 | 2.724 | 464 | 216 | 112 |
| Duet Shared | Raised | 768 | 274 | 33.60 | 2.663 | 458 | 220 | 131 |
| Duet Shared repeat | Ordinary | 1536 | 1047 | 17.99 | 2.685 | 889 | 474 | 253 |
| Duet Shared repeat | Raised | 1536 | 560 | 33.26 | 2.656 | 880 | 480 | 287 |

A return is the first arrival at 0 after leaving it. Compare the
two clocks from just after departure through that same return.
The last column counts joint events per original panel. Missing
returns stay in the denominator. The repeated raised panel has
115 strictly longer readings away among 480 returns. These trips
test a [limit of fixed durations per tick](README.md).

The raised minus ordinary changes in moves are $-0.897\pm0.059$,
$-0.061\pm0.072$ and $-0.029\pm0.051$ respectively. Each error uses
independent releases. In the first Duet Shared panel the mixed
vacancy alone gave $-0.427\pm0.147$. That difference motivated
the separate repeat. It gave $-0.008\pm0.099$ on this cut.
The first ready fractions at 13 have raised to ordinary ratios
.537, .545 and .535 against $\exp(-20/32)=.53526$.
The ratios of ordinary to raised mean questions are .528, .534
and .541.

No lower Duet Shared run in either uniform panel recorded a
funding refusal. In 2304 independent ordinary starts the one-sided
95% bound on the balanced mean probability of at least one such
refusal is $1-.05^{1/2304}<.00130$. For unequal risks use the
arithmetic mean bound on the product of no-refusal probabilities.
This bounds the discrepancy probability for the [common clock comparison](README.md)
on the same finite window. It gives no guarantee for a longer trip.

### A higher price at one destination

On a funded offer to a fresh home with moving ballot and ready
holder, let $n,m$ be the incoming spare counts at holder and receiver.
The receiver retains the upper block until it has hosted the sign.
The two forecasts for a move are $p\exp(-m/32)$ on Duet and
$p\exp(-\max(0,m-n)/32)$ on Duet Shared with
$p=\exp((\gamma-3)/16)$. The reader sees the earlier trajectory and
incoming prices for this test. It withholds the peer answer.

With 6 alone raised, Duet gave **71** first moves to 6 on 189 eligible
offers against 67.85 expected over those offers. Duet Shared gave
**67** on 127 against 66.54. The latter is 67 of 384 releases
compared with 253 of 768 at ordinary prices. The observed preference
goes against an enhanced first entry into the higher reserve.
The per-release log score gains of the shared forecast over the
independent one on all fresh destinations of this panel are
$-.948\pm.091$ and $+.436\pm.040$ nats respectively.
In the first uniformly raised Duet Shared panel there were 1568
fresh arrivals against 1586.98 predicted, a residual of
$-.0247\pm.0123$ per release. The repeat gave 3106 against 3117.83
or $-.0077\pm.0084$ per release.

## Reproduce the comparisons

Use the repository dependencies from the root with assertions
enabled, one BLAS thread and fresh output directories. Each command
writes only to the named experiment directory or prints its result.

~~~sh
m=model.candidate_laws.duet.experiments.duet_shared
python -m "$m.flight" runs
python -m "$m.flight" repeat --repeat
python -m "$m.read" runs
python -m "$m.read" repeat
python -m "$m.replay" runs
python -m "$m.replay" repeat
python -m "$m.phase"
python -m "$m.blind" pairs
python -m "$m.calibrate" pairs verify
python -m "$m.calibrate" pairs train
python -m "$m.calibrate" pairs score
python -m "$m.confidence" pairs/predictions.json
~~~

Original manifests below are SHA-256 digests of the local run
files with NumPy 2.3.5 and Python 3.13.2. The manifests include
source hashes. The wrapper for the first panel used just a filename
for each law, so its two candidate filenames collided. The separate
input log preserves both. The repeat uses qualified paths.
A source metadata change or a different numerical build can change
a manifest hash. Compare the run digests independently.

| Panel | Starts | Contacts | Original manifest SHA-256 |
| --- | ---: | ---: | --- |
| Flights | 3840 | 678268 | `b3c5949a1c9c75ad6175be8ca2b3392977657f0ffd3ec3517b8ceda0328fc6c7` |
| Repeat | 3072 | 570490 | `588e07087e400702dacbc251302839081136eee760eef4ec52afa461998898ca` |
| First contacts | 65536 | 316585 | `c2872070c81bfb6919b79dc006c0acf5190e6137b2e4539249a20317dbf28051` |
