# A return can make one clock look faster

Duet L0 · 2a and 2b · Two local clocks between the same events

**Observers 0 and 6 count 101,295 and 80,528 questions over the
same 25,929 round trips.** Their ratio is 1.25789. Accounting for
how the end event was selected predicts an excess of four fifths
of a question per trip at 0. The corrected ratio is 1.00030.

[Replay](bracket.py) · [Counts](bracket.json) · [Original draw](SAMPLE.md).
Run `python -B -m model.candidate_laws.duet.openwave.second_visit.bracket`
from the repository root. This replay retains two more local counters
per observer and reproduces the original histogram exactly. The
predictions for the counters were specified after inspecting the
original histogram and before extracting the new totals.

## Which events are shared?

Use the [two-visit opening](README.md). Count from just after the
successful 0→6 launch through and including the first refund 6→0.
Use only trips where the next movement of the sign is this refund.
Keep every intervening question including refusals. A hold does not
end the visit. Match both events in the local journals. Let $Q_j$
be the number of questions at $j$ on this bracket and $T_j$ the
number of its ready answers. No observer needs a count at 0 stopped
by a distant cancellation.

## Why the difference is exactly .8 in expectation

For the proof only, sum the lottery over contacts touching 0 or 6
until the first departure from 6, **including** a cancellation.
The relative offer weights are 85 for 0 alone, 85 for 6 alone and
80 for both. In this sum let $D$ be the question difference and $L$
the number of contacts. Each increment has conditional mean zero
and second moment $170/250$. Also the conditional probability
of touching 6 is $165/250$. The uniform exit probability bound
gives a geometric tail. Summing the stopped differences and their
squares therefore gives

$$
E D=0,\quad E D^2=(170/250)E L,\quad E Q_6=(165/250)E L.
$$

For every preterminal history, conditional on an exit, one of the
five equally weighted settings returns the sign. The others cancel
it. Each uses one ready answer at 6 and one equally priced upper
peer. The refund adds a question and ready answer at 0. None of the
other four does. In particular the preterminal history and $Q_6$
have the same distribution conditional on any of the five settings.

Let $X$ be the observed difference $Q_0-Q_6$ on a refund. In the
unconditional calculation $D$ has the law of $X-I$, with $I$ an
independent Bernoulli variable of mean $4/5$. Hence on the **shared**
brackets alone,

$$
E X=.8,\qquad E X^2=(170/165)E Q_6+.48,\qquad
\operatorname{Var}X=(170/165)E Q_6-.16 .
$$

The upper hand at 0 has a constant ready probability $d$ at every
question before ending. In the stopped lottery its compensated sum
$T_0-dQ_0$ has zero mean. On a refund both the question and the
ready count at 0 increase by .8 in mean compared with that lottery.
The ready exit hazard at 6 is $65d/165$. Thus the two further
predictions on shared brackets are

$$
E T_0=d E Q_6+.8,\qquad E T_6=165/(65d).
$$

These identities use $d=.976409827\ldots$ from the first-visit
admission law. They would change with unequal approval rates across
exit partners or a different rule for closing a bracket.

## Replaying the local questions

| Sign | Trips | $Q_0$ | $Q_6$ | $T_0$ | $T_6$ | Mean excess | Corrected question ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Double | 13,023 | 50,935 | 40,580 | 49,996 | 33,848 | .79513 | .99844 |
| Vacancy | 12,906 | 50,360 | 39,948 | 49,440 | 33,300 | .80676 | 1.00218 |

The corrected ratio divides the total $Q_0$ less .8 times the
number of refunds by total $Q_6$. Each of the four moment residuals
on each sign is within 1.6 empirical standard errors of zero.
The uncertainty estimate uses independent conditional launches,
with each bracket contributing one residual. The separate
[shortfall in eligible pairs](FULL.md) remains open.

**What this says about spacetime.** These are equal mean question
rates after correction. The ready counts still differ, and the
two question counts fluctuate from trip to trip. For example,
any number of questions exclusive to 0 can precede an otherwise
immediate return. A fixed multiplier cannot match the exact counts
on every bracket. A noisy clock model, a material process and
additional elapsed intervals can all fit this comparison. It gives
no unique conversion to proper time and no evidence for a
gravitational lapse from the raw 1.25789 ratio.

The [silent return test](SILENCE.md) recovers the relative
frequencies of questions from a separate survival measurement.
It also predicts how often 6 can tick before 0 hears back.
