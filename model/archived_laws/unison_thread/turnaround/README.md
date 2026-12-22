# Can the sender read what happened at the other end?

**On guided returns a single release sign is sensitive to both
the launch contacts and a later remote hold.** Across 1,024 returns
the sign probabilities also distinguish the combined response from
adding separate effects of the two contacts. A full stationary wait
at the far end advances the hand. The experiment controls when
movement is allowed. It measures no free speed.

[Plan](PLAN.md) · [Interaction test](JOINT_PLAN.md) ·
[Recorded returns](results.json) · [Receiver checks](receipts.json)
· [Conditional rates](RATES.md) · [Replay](REPLAY.md)
· [Fresh unguided measurements](../passage/README.md)

## 1 · Ordinary and guided trips

In the first 22 active labels of [two ordinary L3 histories](../natural_return/README.md)
we found one unambiguous qualifying return per sphere among 314
releases each. Both addresses A and B checked their own full deliveries.
The [ordinary forecasts](ordinary.json) are descriptive. The entries
are probabilities of a positive answer. A dash indicates no eligible
independent launch setting.

| Start | A | B | Read at A | Sign | Full | Hide launch | Hide remote | Skip wait turns |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1503001 | 10 | 15 | 4 | − | 0.154 | 0.142 | 0.202 | 0.107 |
| 1513001 | 1199 | 1197 | 8 | + | 0.416 | — | 0.279 | 0.169 |

Two signs settle little. For a controlled comparison the
[preparation](prepare.py) places eight doubles and eight vacancies
on disjoint five-home paths in each of **128 full L1 settlements**.
It orders selected pairs of fresh offers within ordinary support.
The absolute contrasts survive this operation. Each double waits
at A through write 2, then travels A to M to B to M to A.
For each of the four movements the apparatus independently supplies
one, two or three attempts with probabilities 1/2, 1/4 and 1/4.
It inserts one or three additional full writes at B. After return
a vacancy approaches and cancels with the double at A. The hand
is read at A, once. There is no hand read at B during its hold.

The control changes the initial loads and how offer rankings are
sampled. Ordinary [Thread](../law.py) performs every comparison,
field update, hand operation and delivery. Every start ran through
consent and a separate legal replay. [The reader](observe.py) derives
all 1,024 trips from the actual contact words. Each A and B and
homes 0 and 79 verify the same active history, giving 2,304 checked
deliveries. These are copies of 128 histories. The frequencies of
these paths in random starts remain unknown.

## 2a · What can A predict?

Use the setting at each contact given by the difference of its
two recorded opening offers. Mark all three contacts at A on
write 2 and all three at B on every complete stationary write
between arrival and departure. B is two contacts away. These
settings are measured random contrasts. There is no evidence
that B read a request before responding.

Use the calibrated five-level detector, release site and direction,
all recorded interactions through the read and no hand answers.
Two forecasts of the nominal and skipped-turn probabilities on
different copies agree to $3.75\times10^{-14}$. Of 1,024 signs,
217 were positive against 216.32 expected. The conditional
Poisson-binomial two-sided tail lies between 0.98326 and 0.98328.
The [checks](test_turnaround.py) reject missing markers and
readings. A change of an unused contrast leaves the answer
unchanged.

| Test on all releases | Log score | Planned threshold |
|---|---:|---:|
| Independent of launch magnitudes | 52.054 | 5.704 |
| Independent of remote magnitudes | 69.409 | 5.704 |
| No free turn on stationary B writes | 189.052 | 5.704 |
| Additive launch and remote probabilities | 22.949 | 4.605 |

The first three form one family. The [last test](JOINT_PLAN.md)
was added after generation, before scoring. It is separate. No
individual outcome determines which setting occurred. Each row
concerns predictions across repeated settings.

| Extra B holds assigned | Reads | Positive | Expected | Launch | Remote | Skip | Additive |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 512 | 115 | 106.62 | 25.85 | 32.42 | 80.31 | 9.89 |
| 3 | 512 | 102 | 109.69 | 26.20 | 36.99 | 108.74 | 13.06 |

Actual complete B holds include waiting to depart. For one
through five holds the [results](results.json) give separate
counts and scores under `by_full_writes`. The 272 one-hold
returns give −1.534 against the additive response. With five
holds 15 of 117 signs are positive against 23.10 predicted
(two-sided tail 0.0478). The subgroups are descriptive.

### Why the omitted settings test works

The two independent opening errors each have variance six.
Normalize their difference by $2\sqrt3$. Conditional on the
direction, its magnitude $X$ is a standard half-normal under
the specified Gaussian instrument. Write 1 initializes the
links and is never hidden. Thereafter the winning direction
can affect loads, while the magnitude affects a pulse. Neither
the magnitude nor the hand answer drives the field or later
ordering. Keep unmarked settings, trajectories and directions.
Hide the two absolute offer values at each marker. No seed,
commitment hash, later hand answer or other trace of the hidden
setting enters the conditional background.

For $H=P-Q$ the pulse is $\exp(i\sigma XH)$ with known sign
$\sigma$. On eigenvalue differences absorb the sign into $z$ and
use

$$
 E\exp(izX)=e^{-z^2/2}\bigl(1+i\,{\rm erfi}(z/\sqrt2)\bigr).
$$

Average the prediction for answer $y$ over the omitted settings.
Under independence of the answer from those magnitudes, conditional
on the specified background and $y$, the ratio of the full forecast
to this average has expectation one. For skipped turns use a
likelihood ratio against that specified sign model.

For the last test write $p$ for the positive forecast, $X,Z$
for the two independent groups of magnitudes and $S$ for the
observed sign. Define

$$
 d=p-E_Xp-E_Zp+E_{XZ}p.
$$

The conditional means of $d$ given either group vanish. For
any additive response $g(X)+h(Z)$ at fixed background,
$E[Sd]=0$. Since $S^2=1$, the factor
$(1+Sd)^2/(1+E[d^2])$ has mean one. To evaluate the second moment,
split the path before the first remote marker. Let $R$ be the
launch density advanced to the split and $F$ the final detector
effect propagated back to it. Then
$d={\rm tr}[(R-ER)(F-EF)]$. Taking two tensor copies driven by
the **same** angle gives $E[d^2]$ by tracing the product of the
two covariance tensors. [Quadrature and independent forward
checks](test_moments.py) test the integrals.

The product tests require joint conditional independence from
the omitted settings or corresponding fresh-marker conditions
sequentially. For the additive test require independent trials
conditional on the common background or its sequential analogue.
For the specified detector alternatives use independent conditional
sign draws. Under these conditions the product has expectation at
most one with the adverse $10^{-7}$ numerical allowances in
[the score](score.py). Markov's inequality bounds the probability
of crossing 300 by 1/300 for each primary test. The follow-up uses
100. Numerical checks support the tolerance without a formal
roundoff proof. A nonlinear classical memory can pass these tests.

## 2b · Delay is still ambiguous

Measure the labels of departure, arrival, departure back and
return as $d,r,s,u$ at the respective origins. Each active
reference increment is $\pi/(6\log3)$. With equal reference
units the mean A difference $u-d$ is 7.291 writes and B
difference $s-r$ is 3.727. The net $D=(u-d)-(s-r)$ has mean
3.564. It is determined here by the two scheduled intermediate
waits. The sign follows return by one write on 529 trips and
two on 495.

| D in writes | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|
| Recorded | 241 | 240 | 334 | 142 | 67 |
| Expected from the apparatus | 256 | 256 | 320 | 128 | 64 |

One may time a real interaction while knowing little about
physical distance. [The two-rate analysis](RATES.md) shows the
difficulty with taking $D/2$ as a light range.
