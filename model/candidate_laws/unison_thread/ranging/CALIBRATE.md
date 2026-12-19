# Do two independent calculations predict the same sign at B?

**2a · Retrospective calibration.** Use the [255 relay
markers](relay.json) on the three [ordinary L3 histories](README.md).
The hand starts from the reset at M when B receives the deviation.
It experiences two local free turns, three ordered pulses on the
first write and all M pulses up to and including the transfer on
the second. When B sends its reply load, the hand from M moves
to B. Apply the directed link **before** that write's kick,
then every remaining pulse at B. Use B's own even or odd analyser
at the close. The reference tick is $\pi/(6\log 3)$ at each origin.
No elapsed time within a write is supplied.

[Two readers and score](calibrate.py) · [Every probability and
sign](calibration.json) · [Marker selection](RELAY_PLAN.md)

## Which inputs and reliability check?

The sign outcomes were already inspected in this research.
Each forecast excludes them. For every history check the original
files against the [manifest](../compass/view/manifest.json),
audit the commitments and compare both complete deliveries at
0 and 1279. Use their recorded comparison words, appointments
and opening differences. The first opening differences initialize
the links. Use all subsequent recorded gains in their original
orders. No hidden links, fitted initial state, seed, or simulator
checkpoint enters the decoder.

* The [native calculation](../../unison_loom/connection.py)
  takes gains at the lower addresses, uses the rotating loop
  products and exponentiates the two blocks by diagonalization.
  It reconstructs pulses from the recorded angles and applies
  the [Spindle eigensystem](../../unison_spindle/law.py).
* The [second calculation](../../unison_loom/reader.py) builds
  its own oriented loops, takes opposite gains at the upper homes
  and uses prefix and suffix products and scaled Taylor drifts.
  Check the recorded M settings independently before using
  [the reset-hand formula](relay.py). Reconstruct B's remaining
  pulses by the trigonometric form of their generators.

The rates 1, 0 and 0.8 multiply M's two free advances alone. Compare
the predicted plus probabilities at each selected answer. For each
start exclude the first write on which **any** absolute difference
exceeds $10^{-7}$ and every later write, including later numerical
agreements. A write without a selected sign has no probability test.
This tolerance concerns the numerical comparison and gives no
proved error bound for either calculation.

For the retained signs let $p_i(r)$ be the native probability of the
actual outcome. Report $\sum_i\log[(p_i(1)-10^{-7})/(p_i(r)+10^{-7})]$.
The count check uses the conditional independent sign draws with
native plus probabilities. Convolve the Bernoulli distributions,
double the smaller inclusive tail and cap at one. These are separate
descriptive comparisons for each history.

## How far do the forecasts agree?

| Start | All marked | First disagreement | Last scored answer | Signs used | With later B pulses | Plus / nominal expected | Count tail | Log vs stopped | Log vs 0.8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1573001 | 105 | 95 | 87 | 31 | 26 | 2 / 5.94 | 0.0682 | 1.510 | −0.632 |
| 1573002 | 35 | None | 75 | 35 | 30 | 2 / 6.41 | 0.0510 | 3.192 | −0.625 |
| 1573003 | 115 | 99 | 98 | 35 | 32 | 8 / 6.77 | 0.7092 | 10.871 | 0.716 |

Only **101 of 255** recorded answers enter these scores. The
first retained window ends at write 94 with no selected answer
between 88 and 94. Its first disagreement is $2.35\times10^{-7}$
in the stopped probability. The third window ends at 98, followed
by a $1.47\times10^{-7}$ disagreement on the stopped probability.
The largest discrepancy among retained forecasts is
$4.79\times10^{-8}$ or smaller. The third prefix strongly favours
advancing over a stopped hand on these fixed settings. None gives
a clear distinction from rate 0.8. Allowing a different unknown
electrical phase would require a different comparison.

## 2b · The same route at different measured electrical costs

Observer 819 reads minus both times on the matched 794 → 817 → 819
route of 1573003. The reset and the two advances at 817 remain
verified. At 190 the reply is the last slot at 819. At 1072 it is
the first, leaving two more pulses. Both forecasts below fail the
agreement check. Triples are conditional plus probabilities at
rates 1, 0 and 0.8, in that order.

| Reset at 817 | Answer at 819 | Group | Native | Taylor | Largest difference |
|---:|---:|---|---|---|---:|
| 188 | 190 | Low | 0.1646, 0.0365, 0.1325 | 0.1813, 0.2382, 0.2117 | 0.2017 |
| 1070 | 1072 | High | 0.0645, 0.0306, 0.0549 | 0.0894, 0.2031, 0.1057 | 0.1725 |

At those crossings the largest entrywise differences in the
reconstructed link matrices are 1.44 and 1.66. A detector comparison
on these long histories cannot use either reconstruction as a
jointly verified phase calibration. The [link-independent
bounds](markers.json) are unaffected. A clock shift with electrical
cost, a light time and a gravitational response remain unresolved.

## Reproduce

Use the [same full archive](../compass/REPLAY.md) with manifest
SHA-256 `f5c13bd46eb49de4e24a8148ef5fea0c769d9d3b5db913cddaeaff6cc30b7864`.
From the repository root the first command checks the compact event
and score arithmetic. The second re-reads both full deliveries and
runs both propagations through all marked answers. Compare
probabilities at the stated tolerances. Long numerical tails can
depend strongly on floating-point libraries.

~~~sh
p=model.candidate_laws.unison_thread.ranging.calibrate
d=model/candidate_laws/unison_thread/ranging
python -m "$p" | cmp - "$d/calibration.json"
python -m "$p" ../runs/thread-compass-157
~~~
