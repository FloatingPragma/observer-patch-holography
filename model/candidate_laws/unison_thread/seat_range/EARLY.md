# Does a one-write transfer respect the statistical radius?

**The one-interval contrast failed to replicate.** Home 295 recorded
37 versus 8 returns in the first comparison and 17 versus 20 in
the [repeat](../seat_rim/replication.json). Neither difference
calibrates a physical range.

The model predicts unequal **probabilities** of prompt arrival
in at least one pair of opposite preparations under fresh offers
and closing errors in the [rim preparation](../seat_rim/PLAN.md).
That finite implication rules out interpreting these transfers as
an isotropic signal from a source at the given Fisher radius about
295, assuming this centre and a common instrument. Direction-dependent
transport, processing and an observer located elsewhere in the
statistical chart remain open. The final repair law remains open.

[Plan](EARLY_PLAN.md) · [Detector](early.py) · [Readings](early.json)
· [Independent checks](test_early.py) · [Contrast in Lean](ClockPair.lean)

## 2a · A comparison at 295

Use one bit per settled history. Home 295 records a send to 294
on active label 5 and an incoming double from 294 on label 6,
or the bit is zero. Thus the bit is zero on an inside trial.
The detector uses just these local slots and words. The interval
on 295's modular reference is $\pi/(6\log3)$. The four deliveries
verified for this panel are at 0, 319, 294 and 258. They include
295's active comparisons. No private seal at 295 is assumed.

## 1 · Which choices can affect the mark?

Fix the seat where the double ended on 5. The next priority on
each comparison uses the closing meter and the two starting loads.
The closing meter on 5 is fixed by the earlier loop update, the
local gain and fresh error. The [update](../../unison_shuttle/law.py)
uses the pre-existing transport to evaluate that loop. The offers
on 5 can change the gain. On the seven contacts, specifying the
seat fixes the gains. The other two trees change gains and closing
loads elsewhere.

To test whether those remote changes could reach the mark, work
backwards from the contact 294–295 on 6. Include any possible
earlier comparison at either home and repeat. For unequal loads
include both signs of priority. A zero priority here has probability
zero under continuous closing errors. For equal loads use zero,
retaining only earlier ballot visits among ties. An earlier contact
must have at least the current priority, so its sign can only
stay the same or increase in this traversal.

In seat order 294,213,300,221 the search includes respectively
23,8,5,2 contact and sign combinations. It checks **before**
using the score of a candidate contact that neither endpoint is
in either remote tree. The starting loads elsewhere agree within
each seat. Thus no remote choice can enter the scan. The outcome
can depend on the chosen seat and fresh local draws. Their
conditional law is the same across instrument widths, signs and
axes within that seat. An independent traversal checks every
actual predecessor against the overestimate.

Write $A,B,C,D$ for the four conditional mark probabilities. As
in the [earlier study](README.md), $D=0$. For A the scan finds
no entering vacancy anywhere among the possible predecessors.
Partners 292 and 293 are single and cannot meet anyone before 295
in that scan. Require both 294 offers with 213 and 300 to favour
retention at 294, and its offer with 295 to favour transmission.
These three independent winner directions suffice, whatever the
order. Even if a second double meets 294, the load at 294 remains
two. Hence $1/8\le A\le1/2$. The upper bound needs only the single
transmitting winner. This lower bound strengthens the pre-count
positivity prediction. It concerns a word at 295. Verifying
individual identity requires tracing the intervening comparisons.

## 2b · A directional prediction

Let $q$ be the chance of the outside branch and
$d=\operatorname{erf}(k/\sqrt 2)$. Within each exterior pair of
favoured seats the unconditional seat probability is $q(1+d)/4$.
The other two seats have weight $q(1-d)/4$. Negative polarity
favours 294 and 300 on axis 0, and 294 and 213 on axis 1.
For negative minus positive mark probability, [Lean](ClockPair.lean)
checks

$$
 \Delta_0+\Delta_1
 =\frac{qd}2[(A+C-B-D)+(A+B-C-D)]
 =qd(A-D)\ge qd/8 .
$$

Opposite preparations have the same radius from equal weights
in the [seat metric](../seat_stock/GEOMETRY.md). A range-only
reading with that centre would give zero in each contrast. The
strict inequality at positive width gives an observable difference
before fitting any transport parameters. It says nothing about
a hypothetical calibrated light echo on a different instrument.

## Direct resolution on the 960 settlements

Use one preparation of L2-1552002 with 960 complete continuations.
The first four writes are shared. Given this opening and the frozen
offers elsewhere on 5, the draws use distinct streams [1552002,181,i].
The pilot used [1552002,180,i]. The probability tests assume
independent continuations conditional on this preparation. There
is no sample of 960 independent initializations.

| Sign of preparation | Negative | Positive | Conditional upper tail |
|---|---:|---:|---:|
| Primary, axes 0 and 1 | 37/256 | 8/256 | 0.00000347 |
| Ordinary, axes 0 and 1 | 5/64 | 3/64 | 0.358 |
| Axis 2, nonzero widths | 10/128 | 8/128 | separate |
| Axis 2, ordinary | 1/32 | 5/32 | separate |

The first line meets the planned directional test in this sample.
The [strata](early.json)
include every pair and its pilot forecast. All 77 marks agree
with 294's outgoing words. Following the transfers forward and
backward identifies the original double on 75. In 577 and 880
a meeting of doubles prevents that identification. Keep both
as marks. All 217 inside settings gave zero.

| Exterior seat | 294 | 213 | 300 | 221 |
|---|---:|---:|---:|---:|
| Pilot marks | 9/36 | 2/27 | 2/26 | 0/38 |
| All new marks | 49/201 | 18/179 | 10/185 | 0/178 |

## Why the observed excess needs another check

The expected primary excess is at least 4.87 by the three-offer
bound. Substituting the pilot probabilities predicts 9.74. The
observed 29 is much larger. **Do not use 29 as a calibration.**
The following diagnostics were chosen after seeing this gap.

A trial is eligible when the gate opened and 295 brings a single
to a double at 294 in their comparison on 6. Determine this from
the incoming loads before reading the winning direction there.
The independent final offer should transmit with probability 1/2.

| Sign | Trials | Eligible | Marks | Winning direction on all trials |
|---|---:|---:|---:|---:|
| Negative | 256 | 60 | 37 | 143 |
| Positive | 256 | 28 | 8 | 121 |

Given eligibility alone the expected excess is 16. The final
winner contributes the other 13 above this expectation. Within
each seat, hold fixed the sign counts and total eligible. The
conditional upper tail for eligibility is 0.118. Within each
seat's eligible trials, hold fixed sign counts and total successes.
The upper tail for winning is 0.00341. The corresponding test
for marks within seat across all primary trials gives 0.00134.
These are exploratory checks. The [offer audit](../seat_rim/test_trials.py)
checks all winner directions against the independent streams.

## The fresh comparison failed

Under the [repeat plan](../seat_rim/REPEAT_PLAN.md), 512 fresh
settlements at the same settings gave [17/256 versus 20/256](../seat_rim/replication.json)
at 295. The registered upper tail was 0.752. The eligible counts
were 41 versus 31, giving an expected difference of +5 with a fair
last offer. Its realized contribution shifted that difference by
−8. All 37 transfers have unique ancestry. None of the 125 trials
ending at 221 on write 5 was eligible.

An [independent check](../seat_rim/test_replication.py) reproduced
all 512 readings, including the fresh opening directions, 294's
outgoing comparisons and the upper tail. It checked delivery
times for all five seals including 295 and agreement of the
recorded active digests. Full packet verification belongs to
the settlement run. Keep the two tests separate. The first
contrast remains unconfirmed.

## Replay

From the repository root with the [settled archive](../seat_rim/view/manifest.json),

~~~sh
d=model/candidate_laws/unison_thread/seat_range
python -m model.candidate_laws.unison_thread.seat_range.early | cmp - "$d/early.json"
python -m pytest -q "$d/test_early.py" "$d/../seat_rim/test_trials.py" "$d/../seat_rim/test_replication.py"
(cd Lean && lake env lean "../$d/ClockPair.lean")
~~~
