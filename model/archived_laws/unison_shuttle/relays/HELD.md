# A fresh test of the first move

**The broad prediction fell short. The calibrated prediction
survived.** On a sixth fully settled sphere the earlier electric
readings improved the conditional forecast of where an isolated
charge moved, compared with using the specified charge gradient
alone. Other rules preferring that gradient remain possible.

## 1 · One new history

Before execution we fixed the [test](HELD_PLAN.md), including
the history, both predictions and the error allowance. The
[manifest](held_l3/manifest.json) pins the code and the prior
results. Start 1240030 was the first random neutral opening
with at least one double from 1240001. It had 179 doubles and
179 vacancies across 1,280 homes. [Shuttle](../law.py) ran the
quiet preparation to consent in 4,113 active writes. Every
home ended with load one. The full Collider execution and a
second legal order agreed on all recorded transactions and meters.

[Receiver 0](held_l3/receipts.json) obtained its last receipt
at version 4160 and sealed at 4161. Receiver 1279 sealed at
4157. They agree on the same active history. Their private seal
records differ. Active labels count $\pi/(6\log 3)$ per write at
each origin. The prediction uses only the allowed earlier inputs
in that shared history. It does not assume that 0 knew a remote
report before delivery.

## 2a · Where did the charge go?

Of 2,846 preselected [tied outlet pairs](STEERING.md), 1,450
had a positive first choice on the pair and 705 resulted in
a first move on the pair. There were no positive ties.
At 1,007 opportunities the third spoke won above threshold.
The remaining 389 had no positive priority.

The primary prediction uses the earlier average
$A=(Y_t+C_{t-1})/2$ when it opposes the charge gradient. It
uses neither the current guide nor the next opening. Here
are all six components of that [strength test](WEIGHT_PLAN.md).
Each row is contained in the one above.

| Minimum magnitude of $A$ | Opportunities | Correct moves | Wrong moves | Other outcomes |
|---|---:|---:|---:|---:|
| 0 | 1,097 | 122 | 134 | 841 |
| $\sqrt6$ | 214 | 36 | 16 | 162 |
| $2\sqrt6$ | 7 | 4 | 0 | 3 |
| $3\sqrt6$ | 1 | 0 | 0 | 1 |
| $4\sqrt6$ | 0 | 0 | 0 | 0 |
| $5\sqrt6$ | 0 | 0 | 0 | 0 |

The earlier 50 hits and one miss at $2\sqrt6$ on 1130007
motivated this check. The four hits in the fresh test give
little discrimination. The full primary log e-value was
**1.14** against a required **7.24**. None of the six broad
comparisons clears that threshold.

## 2b · Does the specified charge gradient give the right odds?

The narrower forecast allows the unordered pair of current
guides and third competitor. It asks whether the conditional
odds have the specified charge-gradient calibration with
independent Gaussian errors. It keeps all opportunities.
The [finite implication](Odds.lean) translates the contrast
and gap into odds. A separate check measures the change in
directional log odds by the next openings, whose errors are
independent of the selection.

| Test on 1240030 | First move | First rank |
|---|---:|---:|
| Wide, opening only, log e | −0.57 | −0.27 |
| Wide, average, log e | 1.14 | 4.03 |
| Wide, average with loop, log e | 0.08 | 0.30 |
| Calibrated, average, log e | **10.66** | **24.17** |
| Calibrated, average with loop, log e | **9.60** | **21.97** |
| Next opening, all, z | **4.71** | **7.07** |
| Next opening, actual direction against gradient, z | 2.19 | **4.54** |

Bold entries clear the shared 1% allowance over 14 tests,
with $\log(1400)$ for log e and 3.38404 for absolute z.
On all 705 moves the estimated sum of directional log odds
changes relative to the gradient is $333.06\pm70.66$ (one
standard error). The 276 moves against the gradient alone
give $85.57\pm39.02$. The second sum stays unresolved.
[All scores](held.json) and [replay instructions](REPLAY.md)
include the other readings.

Under this calibration earlier field records contain information
about later motion beyond the specified gradient. The simpler
earlier average already suffices for that result. This test
does not establish a need for the latest loop correction.
Contact ordering is supplied by Shuttle. Neither its physical
origin nor a universal response to energy follows from this
comparison. A surface process remains compatible with the data.
