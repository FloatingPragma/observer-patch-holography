# What observer 1 can read alone

Duet L0 · 22 December 2026 · 2a and 2b

**The next question at 1 can distinguish two placements over repeated
trials.** After the [common start](SETTLE.md), score one if the very
next question at 1 is face 5 with the original sign at 6 on arrival.
Score zero otherwise, including no next question. Use every start.

The launch and starting marker are part of the preparation.
From then on, 1 needs the face identity and the incoming load
at 6 on **its own** contact report. It uses no partner history,
version count or tags from the changed homes. Neither 12 nor 16
participates in any question at 1. One observation does not locate
the source with certainty.

[Reconstruction and replay](local.py) · [All counts](local.json) ·
[Original sample](SAMPLE.md). From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.face_clocks.local
~~~

## Prediction without a fit

Before 1 hears anything, the sign may leave 6. Let $F$ be the
probability that 1 records the target **before any departure**,
and $U$ the probability that the first departure is a refund to 0
before 1 hears. Work in units of 1/1200 of the proposal probability.

* Questions at 1 have weight 165. Only the 25 face-5 units reach
  both 1 and 6. All five answers stand, including refusals.
* Departures at 6 are disjoint from questions at 1. Each of the
  $m$ possible departures has weight $13dx$, where $d$ is the
  upper peer's readiness and $x$ the current readiness of 6. There
  are five settings with the opposing load at 16 and three with
  it at 12. In both placements one setting refunds.
* Until departure, 6 stays in the lower three levels at price 3.
  Thus $p_0\le x\le p_1$ with $p_0=.8290291$, $p_1=.8824969$
  and $d=.9764098$. The inequalities apply after any preceding
  sequence of answers and holds.

Condition on the first of a question at 1 or a departure at 6.
The hazard bounds apply on each preceding history. Each departure
setting has the same conditional weight. Hence

$$
\frac{25}{165+13mdp_1}\le F\le
\frac{25}{165+13mdp_0},\qquad
\frac{165}{25}F+mU=1 .
$$

Observer 1 cannot verify continuous presence. The sign might
have left and come back unseen. A cancellation destroys the only
sign of this type. After a refund, [exhaustion of all pre-cancellation
records](settle.py) shows that restoring it at 6 requires the
moving 0→6 setting. That proposal must beat every question at 1,
a race with odds 13 to 165. Even then the next question at 1 must
be on face 5. Independence of subsequent proposals bounds the
probability $L$ of the actual local reading by

$$
F\le L\le F+U\,\frac{13}{178}\frac{25}{165}.
$$

The upper bound increases with $F$ after substituting for $U$.
It allows every attempted restoration to succeed. Therefore, for
both signs and **every** allowed intervening lower-sector hand,

| Opposite at | Bounds on $L$ rounded outward | Hits / 131,072 | Measured fraction |
| --- | ---: | ---: | ---: |
| 16 | [.113117, .115417] | 14,987 | .114342 |
| 12 | [.125877, .127774] | 16,750 | .127792 |

The population predictions are separated by more than .01046
using unrounded values. The second sample fraction is slightly
above its population upper bound. The simultaneous 99% intervals
from the counts are [.11061, .11815] and [.12387, .13178] rounded
outward. Each contains the corresponding predicted range. These
intervals average the two sign endpoints of four exact binomial
intervals with a Bonferroni correction. This follow-up was chosen
after the five-clock comparison. It reuses those starts.

For the actual launch a more precise forward prediction uses the
[interior map](README.md). There are 305 units touching 1 or 6.
A surviving interior step that avoids 1 has map $165K/305$, since
the only common question was already excluded from $K$. With
$y=(I-165K/305)^{-1}x_{\rm start}$, one gets
$F=(25/305)\,\mathrm{tr}(y)$ and
$U=(13d/305)\,\mathrm{tr}(Ry)$. The receipt checks the normalization
above. These predictions do not use the counts.

## How many returns could fool 1?

| Placement | Sign | Continuous presence | Earlier refund | Possible restoration | Actual restoration seen |
| --- | --- | ---: | ---: | ---: | ---: |
| 16 | Double | 7,368 | 3,134 | 39 | 26 |
| 16 | Vacancy | 7,574 | 3,167 | 37 | 19 |
| 12 | Double | 8,428 | 3,414 | 34 | 20 |
| 12 | Vacancy | 8,275 | 3,487 | 43 | 27 |

The local count adds the first and last numerical columns.
The middle columns audit the inference. They are hidden from 1.

The replay reproduces the original histogram digest. On each
refund before 1's next question, it draws a new list of ordinary
future proposals through that question. Only 153 lists can produce
the reading. For those lists, it also reconstructs any omitted
contacts and runs the native instrument. Before launch, the identity
of the first approved comparison touching 0 or 6 is independent
of the preceding rejected offers on the sharp preparation. The
replay samples the earlier history up to that approval and substitutes
the conditioned launch. Its work answers have the same output rays.

Before the first marker the replay restores proposals missing 6.
After the marker it restores proposals missing all five observers.
These omitted runs end at the first proposal touching the relevant
set. They leave the retained answer probabilities unchanged, since
they can only rotate the relevant passive hands within their upper
sector. The script checks the retained probabilities, samples the
refund work and tag and runs each possible continuation until the
report or an earlier strict cancellation. Future proposals and
completion draws use separate streams beginning with 202612220225.
The [receipt](local.json) identifies candidate and successful
continuations by row within each original sign and placement.

**Control.** Conditional on a hit, 1's own ready probability must
still be $d$. It had no previous contact since the marker and
retains an upper hand at price 3. It was ready on 14,627/14,987
and 16,384/16,750 hits. Two-sided binomial probabilities under
that prediction are .726 and .140. The effect is in which sign 1
sees on its next contact. Competing cancellation and the ordinary
proposal rule explain it. It does not determine a spatial range,
a signal speed or a gravitational clock rate.
