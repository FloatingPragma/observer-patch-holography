# Can the sender hear a chosen delay?

**Yes, with a receiver that can hold a payment.** The sender
recognizes 1,936 of 3,072 private choices from the time of return
on its own clock. [Duet Shared](../README.md) supplies the contacts
and local measurements. The experiment adds a payment veto. This
ability is absent from both rules in the [free runs](../ECHO.md).
The final law remains open.

## 1 · What changes

Keep the single spare half and upper hands on Level 0. Whenever
a home receives the half, a [controller](delay.py) draws a fresh
fair bit from that home's independent stream. On zero it lets
the law run. On one it refuses outgoing payments until the home
has marked 32 ready load answers since receipt. The driver uses
`Receiver.offer` for every proposal. Every question and readiness
measurement remains, including failed attempts. A held payment
leaves the half where it was. Every later recipient draws again.

## 2a · What the sender can know

A sender predicts zero if it receives the half before its 24th
subsequent ready face answer and one otherwise. Its [reader](score.py)
gets only its own face marks and signed payment changes in local
order. It can stop before the return. The guess concerns the bit
at the first recipient. No bit, route or other observer's clock
enters that guess. A separate tape of unused bits checks chance
agreement.

Use the [clock rates](../ECHO.md) $f,u$ per free payment. While
payment is blocked, the next holder load mark competes only with
face marks at the sender. Thus the generating functions of face
counts for free waiting and for the extra hold are

$$G(t)=(1+f(1-t))^{-1},\qquad W(t)=(1+(f/u)(1-t))^{-32}.$$

A specified first bit $b$ gives $GW^b$. Later holders give
$M=G(1+W)/2$. For sender $A$, remove $A$ from the uniform neighbour
walk. Write $Q$ for the remaining transition matrix and $e$ for
the column of probabilities to pay $A$. From the first recipient,
the distribution through return is the corresponding component of

$$GW^b(I-MQ)^{-1}e.$$

Sum degrees zero through 23 using the links from training.
The [independent sum](test_delay.py) over one to 64 payments gives
the same answers on all directed links. The first 65 free waits
alone have probability below $10^{-14}$ of meeting the deadline,
bounding the omitted probability.

| Reading | Predicted | Observed ± SE |
| --- | ---: | ---: |
| Early return, bit zero | 28.11% | 408/1,522 = 26.81% ± 1.15% |
| Early return, bit one | 1.13% | 22/1,550 = 1.42% ± .30% |
| Correct, fair symbols | 63.49% | 63.02% ± .80% |
| Agreement with unused symbols | 50% | 49.61% ± .79% |

Each of 64 independent releases contributes its first 48 departures.
Every deadline is resolved, allowing further payments under the
same rule. The errors keep each release together. A late return
alone gives weak evidence. Most immediate releases also arrive late.

## 2b · Clock comparison after publication

Match complete trips within the first 48 payments. Let $H$ count
the 32 blocked load marks for every one on the route, including
repeat visits. Given the bits, route and reported dwell counts, the
predicted sender count is

$$\rho(D-H)+(f/u)H.$$

Treating the chosen marks as ordinary observed waits gives $\rho D$.
It misses $32(f/u-\rho)=2.22$ marks per hold. During an ordinary wait
a payment could have interrupted the count. During a hold it cannot.

| Trips | Count | Error with hold | Error using only ordinary waits |
| --- | ---: | ---: | ---: |
| Direct | 1,008 | .07 ± .26 | 1.22 ± .27 |
| Longer | 1,078 | −.50 ± 1.66 | 12.89 ± 1.66 |
| All | 2,086 | −.22 ± .93 | 7.25 ± .96 |

The 986 other starts enter the decision test alone. The sender
detects a change in response policy. This experiment supplies
neither independent ranging nor a universal clock.

## Replay

After [training](../ECHO.md#replay), use an unused directory.
The forecast is written before generation. The replay compares
each refusal to the holder's absolute local count at receipt plus
the chosen wait. It checks every private draw and the final cut.

~~~sh
python -m model.candidate_laws.duet.experiments.duet_shared.controls.delay experiment native/direct.json
python -m model.candidate_laws.duet.experiments.duet_shared.controls.score experiment verify
python -m model.candidate_laws.duet.experiments.duet_shared.controls.score experiment score
~~~

Seeds 261005000 through 261005063 alternate origin 0 and 13.
The 1,480,479 comparisons have manifest SHA-256
`204a50abed3bad82e19a48f96fc195b27886bd50ab07376f5720d00a22c649ab`.
The forecast has SHA-256
`701a1793bb3813988cf28478e7cbe21565b8001fb018bf3c3e2aa0ed4d768aad`.
