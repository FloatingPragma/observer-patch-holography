# The same replies restrict signal travel

**2a and 2b · Both bounded Level 202 q97 sources.** Two ways to
split an eight-unit round trip had passed the [payment order test](README.md#how-much-time-did-that-tick-take).
Give 16 a twelve-unit period between replies. Travel of two units
each way leaves four for handling. Travel of three leaves two.
**Both fail** when we also require a steady receipt scale at 33 to
within half a tick at the [measured closes](RATES.md). Travel of one
unit each way with six for handling passes on both paired releases.

This assumes one flight duration d for every matched payment.
With q the period between successive replies from 16 to 7, the
sharp bound in this comparison is

    0 < d/q < 47/438        (about 0.1073).

The choice of an eight-unit round trip in twelve then requires the
fraction spent handling the request at 16 to exceed **33/73 of a
turn**. Neither the eight units nor the uniform travel hypothesis
comes from the books. The more general inequality below also tests
timings with different travel durations.

## From measured response to a timing restriction

Use the [budget reconstruction](RATES.md#recover-a-neighbouring-clock-from-replies)
from 7's replies. Observer 33's closes V₀, V₃₃ and V₈₅ have
relative credits **0, 82 and 219**. Call the issues from 16 to 7
B₀ through B₈₇. On Early, B₃₄ is operation 207 at 16.
The five payments below identify its relation to V₃₃.

    16.207 → 7.210   < 7.211  ← 18.214
                        18.214 < 18.215 → 35.195
                                          35.195 < 35.196 ← 52.178
                                                            52.178 < 52.179 → 33.190

This compares orders at 7, 18, 35 and 52. It is not a signal
travelling backwards. Equal flights cancel at each pair of arrivals,
leaving V₃₃ > B₃₄ + d. Two more payments give

    V₀  = 33.9   < 33.12  → 16.13  < 16.15  = B₂
    V₈₅ = 33.483 < 33.486 → 16.523 < 16.525 = B₈₇.

On Late the indices at 16 and the closes at 33 decrease by one.
The return issues at 33 are 9 and 483. The [reader](joint.py)
verifies every match by door and ordinal on both sources.

## A test without uniform flight

In the first display add the durations of the five flights with
signs +, −, +, −, + in the order shown. Call the sum P. For
i = 0 or 85 let Cᵢ be P plus the respective return flight in the
second display. Set L = B₃₄−B₂ and M = B₈₇−B₃₄. Local order gives

    V₃₃−V₀ > L+C₀,      V₈₅−V₃₃ < M−C₈₅.

Suppose each close at 33 is within e ticks of a scale with unknown
positive duration t per receipt, for 0 ≤ e ≤ 1/2. The first span
is at most (82+2e)t and the second at least (137−2e)t. Eliminating
t gives a comparison requiring neither a chosen rate nor steady
replies at 16.

    (137−2e)(L+C₀) < (82+2e)(M−C₈₅).

The signed sums are unchanged by shifting the observers' time
origins. All terms use a common additive representation of durations.
No scheduler time enters. Variable flight or changes in the reply
period can change the result.

## A sharp test with steady replies and equal flights

Now L = 32q, M = 53q and C₀ = C₈₅ = 2d. The inequality becomes

    0 < d/q < (85e−19)/219.

Positive flight therefore requires **e > 19/85**. The smaller
61/316 limiting error from fitting the closes alone cannot coexist
with these timing assumptions. Even allowing a free choice of t
does not rescue the two earlier examples at half a tick.

For sufficiency the [replay](joint.py) also keeps 7's first 74
calls periodic with period q and fixes the first round trip at 2q/3.
It fits all 87 closes at 16 and 86 at 33. The date of every
corresponding issue agrees across the paired releases except on the
moved link 33 to 16. Use q = 876 comparison units, steps 292 and
340 per receipt at 16 and 33, and the following origins for the
selected closes. The first launch at 7 defines zero in this chart.

| e | d | Origin at 16 | Origin at 33 | Local order |
|---|---:|---:|---:|---|
| 19/85 | 0 | 7008/5 | 2412 | ties allowed |
| 1/2 | 0 | 1314 | 2336 | ties allowed |
| 1/2 | 73 | 1314 | 2336 | strict |
| 1/2 | 94 | 1314 | 2318 | ties allowed |

Only the strict row represents a permitted timing. At half a tick,
mix the dates at 0, 73 and 94 with positive weight on 73 to realize
every flight strictly between 0 and 94. For smaller e mix the result
with the first row, putting weight (e−19/85)/(1/2−19/85) on the
strict result. The step sizes stay fixed so all the error windows
interpolate. This fills the stated range and preserves strict order.

Run `python3 -IBS joint.py`. The result constrains a travel time
under the specified clock assumptions. A range in metres and a
gravitational reading still require a signal calibration and an
independently varied source on the same records.
