# Two clocks on a material return

**974 round trips give two distinct clock readings apiece.** On
43 routes the same three homes perform a complete trip more than
once. At fixed route, load sign and relay wait, the anchor's elapsed
write count can change because an offer postpones the transfer. The
two hand signs contain additional information about free rotation.
They do not resolve a 20% difference here.

[Plan](PLAN.md) · [Contact census](counts.json) · [Received
signs and forecasts](delivered.json) · [Comparisons](results.json)
· [Independent archive control](CONTROL_PLAN.md) · [Control results](control.json)

## 1 · Following the material return

Use the three complete ordinary [Thread L3 histories](../compass/LATE.md).
No setting or wait was assigned. Starting at close 22, follow a
vacancy or double from A to M on write d, from M to B on r, back
to M on s and back to A on u. Stop on a like encounter, cancellation,
different destination or intervening loss of the signed deviation.
The [original selection](../ranging/DURATION.md) requires r equal
to d or d+1. The last leg runs to the first transfer, which can
take longer. A display at A without taking the load is insufficient.

A's reset must occur at close d. A stays single with no load changes
until accepting the load on u. At that contact A's hand goes to M.
M stays single from there through its active read on u. Similarly M
resets at close r, stays single until s and passes its hand to B
when B sends back the load. B remains single through its read on s.
The reset and answer on each path are actual active disclosures.
If s=u, B and M read at separate homes after the corresponding
contacts. B retains the load until s and cannot provide a stationary
single-hand reset of its own at r.

| L3 | Seals at 0, 1279 | M hand read at B | A takes back | Both hands read | Routes repeated | Pairs |
|---|---|---:|---:|---:|---:|---:|
| 1573001 | 670, 666 | 990 | 408 | 403 | 21 | 29 |
| 1573002 | 123, 119 | 293 | 125 | 123 | 5 | 7 |
| 1573003 | 1448, 1444 | 1067 | 455 | 448 | 17 | 19 |

Each receiver checks the same active history. The 1,948 answers
are distinct by history, home and write. Of these, 187 also serve
as a reset for another interval. Only answers are scored. Thread
resets to the same preparation for either sign. A route groups an
ordered triple (A,M,B) on one sphere. Repeated pairs reuse trips.
The [reverse scan](test_returns.py) starts with each possible
M-to-A emission and checks all three earlier transfers independently.

## 2a · Can a repeated journey measure a relative rate?

A's hand advances X = u − d times and M's advances W = s − r
times. These intervals belong to their respective homes. The
reference calibration gives π/(6 log 3) per active write. With the
matched contact labels one has the identity

$$ X = (r-d) + W + (u-s). $$

Holding the outer label differences fixed makes the slope of X
against W exactly one by construction. A fit of that slope gives
no independent evidence for an elapsed-time ratio. To infer a
rate from repeats would require independently calibrated flight
intervals and a correction for waits at the actual contacts.

In 727 trips both legs out of M use the first available contact
with the next home. In 409 the outward and inward legs each start
and end within one write. These are ordered comparisons without
a measured duration below one write. Among the 55 repeated pairs,
47 have the same sign of load. In 20 of those, W is unchanged
but X differs. Five of the 20 still match the first available
outbound and inbound labels relative to the relevant receipt.
Four other pairs have different W but equal X.

**An offer separates the explanations.** On 1573001 a vacancy
travels 417 → 419 → 418 and back. On 38 and 70 the relay 419 visits
417, 416, 418 with words 28, 10, 12. On the next write it visits
418, 417, 416. The [measured words](../ranging/view/hashes.json)
are 28, 12, 40 at 39 and 28, 10, 10 at 71. At 39 the vacancy
passes back to 417. At 71 the offer keeps it at 419. Home 417
sees word 30 and only takes the vacancy on 72. In both cases W is
one. X is one and two respectively. A fixed travel allowance plus
a fixed multiple of W cannot explain both exact labels. This is
a counterexample to that timing rule. A geometry with an extra
service delay is still possible.

### Matching both leg labels and changing the wait

Only these five returns on 1573003 contribute to the three pairs
with equal sign, equal outward and inward delays separately, and
different W. Both routes carried doubles. The last columns give
the actual endpoint signs.

| A → M → B | d | r | s | u | X | W | A hand at M | M hand at B |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 417 → 428 → 422 | 139 | 139 | 140 | 141 | 2 | 1 | − | − |
| 417 → 428 → 422 | 143 | 143 | 145 | 146 | 3 | 2 | − | + |
| 1221 → 1266 → 1267 | 79 | 79 | 81 | 81 | 2 | 2 | − | + |
| 1221 → 1266 → 1267 | 121 | 121 | 122 | 122 | 1 | 1 | − | − |
| 1221 → 1266 → 1267 | 128 | 128 | 129 | 129 | 1 | 1 | + | − |

On the second 417 trip the first return opportunity is on 145.
It is missed. The three 1221 trips use the first opportunities
and both outer label differences vanish. Neither case independently
calibrates a positive radar range.

These five trips lie beyond the checked electrical forecast
window. Bound their sensitivity without reconstructing the late
link. For each reset, propagate the recorded pulses through the
last pulse on the sending hand before it crosses. Denote its two
normalized predictions at rates 1 and 0.8 by v and w. For the
distinct answers on one route, a common continuation under the
two hypotheses and independent detector draws give

$$
  \mathrm{TV} \leq \sqrt{1-\prod_i |\langle v_i,w_i\rangle|^2}.
$$

This follows from the trace distance between the product pure
predictions and contraction under measurement. For the alternative
with an independently adjustable relative phase at each crossing,
a rival can align the two block overlaps, replacing the absolute
overlap by the sum of their absolute values. The resulting ceilings
apply to this particular compensating choice. These are conditional
detector comparisons, with the rest of each recorded setting held fixed.

| Route by A | TV ceiling changing A only | Changing M only | Both | Both with phase compensation |
|---|---:|---:|---:|---:|
| 417 | 0.3575 | 0.2268 | 0.4155 | 0.1287 |
| 1221 | 0.2656 | 0.2693 | 0.3714 | 0.1067 |

Even changing both clocks and allowing any common analyser, the
best error with equal prior odds is at least 29% on the 417 route
and 31% on the 1221 route, to the precision shown.

## 2b · Which forecasts survive the calibration check?

Through u=75 the [two independent link propagators](../ranging/duration.py)
agree to a worst phase-uniform allowance of 4.43 × 10⁻⁸. Use
10⁻⁷ adverse padding and [the earlier phase bound](../ranging/contrast.py).
Compare the same recorded pulses and settings with both frequencies
stopped or multiplied by 0.8 on one role's marked interval. Each
cell gives the natural log likelihood ratio favouring unit rotation
over the rival, first with fixed calibration, then allowing the rival
one fitted relative phase per history and role. This is a retrospective
conditional score. All 335 relay answers already entered the earlier
variable-wait study. The 335 anchor answers are distinct from those.

| History | A stopped | M stopped | A at 0.8 | M at 0.8 |
|---|---:|---:|---:|---:|
| 1573001 | 9.10 / 5.29 | 9.37 / 0.76 | −0.72 / −0.79 | 0.73 / 0.21 |
| 1573002 | 16.16 / 7.33 | 13.70 / 1.85 | −0.39 / −0.39 | 1.24 / 0.31 |
| 1573003 | 9.75 / 5.15 | 16.44 / −2.75 | 0.44 / 0.38 | −0.06 / −1.26 |

A's readings favour rotation over stopping under both comparisons.
The relay comparison is sensitive to phase calibration. The scores
at 0.8 change sign between histories. This supplies no resolved
relative slowing between the two clocks.

### An imbalance that failed to repeat

After looking at these signs we noticed 90 positive M answers
and 47 positive A answers. The difference of 43 exceeds the
conditional prediction of 11.24. The padded independent Bernoulli
upper tail is 0.0005504 before accounting for post-selection.
We [fixed the same statistic](CONTROL_PLAN.md) and checked the
previously settled ordinary L3 histories 1553001 and 1563001.
Those earlier studies used the first 22 labels. On 163 paired
returns after 22 through 75 the observed difference was −11 against
−2.79 predicted. The one-sided upper tail was 0.9024. This archive
check misses the specified 0.01 cutoff. In a separate code audit,
all 996 early answers agreed with the registered random draw
thresholds. No draw supplies an observer's prediction. These
counts give no replicated clock difference.

## Replay

Use the [original 157 files](../compass/REPLAY.md) and the two
[earlier runs](../passage/REPLAY.md) in sibling directories
`thread-passage-155` and `thread-passage-156` under `../runs`.
The test suite and score run from the included compact packets.

~~~sh
p=model.candidate_laws.unison_thread.repeated_return
d=model/candidate_laws/unison_thread/repeated_return
python -m "$p.read" | cmp - "$d/counts.json"
python -m "$p.extract" ../runs/thread-compass-157 | cmp - "$d/delivered.json"
python -m "$p.score" | cmp - "$d/results.json"
python -m "$p.control" ../runs | cmp - "$d/control.json"
python -m pytest -q "$d/test_returns.py"
~~~

Counts list the histogram as outward, wait, inward, frequency.
Matched paths use (q,d,r,s,u,e,l), where e and l are the earliest
outward and inward contact offsets at M. Each delivered row
identifies (A,M,B,q,d,r,s,u), followed by the two offsets and the
clock records. Each sign pair is reset then answer. Probability
columns are ordered 1, 0, 0.8. Late bound columns use common
continuation followed by independent phase compensation.
