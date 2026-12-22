# What can home 541 tell from one sign after reunion?

**The sign was minus in both runs.** In the [matched
reversal](../seat_clock/PULSE_PLAN.md) on L3-1973001,
receiver 0 can predict a change in the probability of plus
at 541 from 0.2114 to 0.0657. Even with these two calibrated
alternatives known in advance, discrimination from the sign
alone has only 57.28% predicted accuracy for equally likely
arms. Other matched release signs through label 63 cannot
improve that particular decision.

[Verified pair](pair.py) · [Calculation](compare.py)
· [All results](results.json) · [Checks](test_reunion.py)

## 1 · Which path is the same?

Use arms 00 and 10 from the [pulse receipts](../seat_clock/pulse_view/manifest.json).
Each is a complete Thread settlement, with the same initial
loads and the same measurements through 20. At the last
appointment of 543 on 21 exchange the two actual offers on
seam 1796 in arm 10. The other contacts through 21 keep
their offers. This is a paired preparation with shared draws.
The meter repeats 01 and 11 supply no new hand trials.

| Arm | Active writes | Seals of 0 and 1279 | Load path from close 20 through 22 | Live transfers from opening |
|---|---:|---|---|---:|
| 00 | 652 | 700 and 696 | 543 → 540 → 543 → 541 | 32 |
| 10 | 311 | 359 and 355 | 543 → 541 | 30 |

Both paths start with the vacancy at 1194. Neither meets a like
load. On 21 the reference vacancy goes to 540 while the reversed
one stays at 543. On 22 the reference returns to 543 before
going to 541. Both end this write at 541 and both cancel with
538 on 23. After the two remaining appointments the same
detector at 541 actually reads the sign. The reference clock
counts $\pi/(6\ln 3)$ per active interval at each origin.
A transfer within a write has no additional assigned duration.

## 2a · Which prediction changes?

At seal, 0 can read both endpoint words of every contact in
its own history. Withhold all signs from the [two hand
readers](../seat_hands/README.md). They use the recorded offer
contrasts and transfers with the calibrated turn, interaction,
link response and detector. Across both histories and all
first releases through the earlier [numerical
limit](../seat_wave/STAY.md) of 63, probability disagreements
are below $6.4\times10^{-11}$. A separate multiplication of
the [path operators](../turnaround/forecast.py) checks the
reading at 541. The predicted operations agree through 20
and again throughout 23 within $10^{-10}$. The changed
contacts on 21 and 22 include both pulses and transport.

For the two forecast probabilities p and q the optimal
equal-prior success from the sign is $(1+|p-q|)/2$.
The mutual information between a fair arm choice and this
sign would be $h_2((p+q)/2)-(h_2(p)+h_2(q))/2$, or 0.03352
bits using binary entropy. This conditions on the two possible
measured settings and withholds the arm label. Anyone reading
the source words directly already knows which path occurred.

A different analyser could in principle extract more under
the same conditional model. The two normalized response
columns v and w predict a maximum probability difference
$\sqrt{1-|v^\dagger w|^2}=0.84727$ [over all binary
analysers](../ranging/RELAY.md). This would permit 92.36%
accuracy with an optimal instrument. The only actual analyser
here is the one at 541 with probability $|v_0-i v_3|^2/2$.
The two minus readings do not measure the probabilities or
establish the sensitivity of a different instrument.

## 2b · Do other matched releases change the decision?

Within each history receivers 0 and 1279 agree on the active
reports. Across the two preparations, all 306 first releases
of opening vacancies and doubles in this window match by
opening origin under the rule, detector and label. Of these,
284 occur before 21 with identical forecasts. Of the 22
remaining releases, only the one from 1194 avoids like meetings.
It is also the only one with different contact words or
different live transfers.

Seven other positive probabilities shift by more than
$10^{-7}$. Their recorded pulse contrasts agree to within
$1.8\times10^{-15}$. Every crossed seam on those paths
has identical prior gains on that seam, including crossings
after cancellation. If only its own gains and common opening
set a seam's link, the probability difference would be at
most twice the sum of the absolute pulse angle differences.
This follows by telescoping the unitaries of norm one and
using the port generators' unit norm. The calibrated forecast
instead lets the ring forces alter the links. This is a
difference of predictions. Four observed signs outside 541
differ between arms. All four use different sequential draw
positions, as checked by counting earlier active answers.
These changes do not by themselves demonstrate propagation.

### A finite limit for this instrument

Under the law's conditional independent sign draws, answer
probabilities multiply within each preparation. Given a plus
at 541, form the likelihood ratio for 00 over 10. For each of
the other 21 releases choose whichever answer minimizes its
factor. Repeat with a minus at 541 for 10 over 00. Even
subtracting $10^{-7}$ from each numerator and adding it to
each denominator, the two lower bounds are **3.1019 and
1.1826** respectively. The [test](test_reunion.py) verifies
the minima independently by splitting all $2^{21}$ patterns
into two groups of factors. The numerical allowance is an
assumption on the two calculations.

Consequently the optimal equal-prior classification from
these signs always follows 541 alone. Other signs can change
confidence. The bound excludes the [other meters at
0](../seat_clock/signal.json), ordinary contact words and all
later data from its input. No extra trial, travel time or
gravitational clock shift follows.

## Replay

In the [Thread environment](../REPLAY.md), run from the
repository root. The reference prefix comes from the pinned
[delivery](../seat_clock/view/L3-1973001.npz) with its original
complete receipt. The first two commands below regenerate
the [arm 10 extract](exchanged.npz) in reverse legal service
order from initialization to consent. The extractor checks the
entire stored receipt and both seals before projecting 0's
delivery. The comparison and tests use both pinned extracts
so a different numerical platform can check the same records.

~~~sh
p=model.candidate_laws.unison_thread.seat_reunion
d=model/candidate_laws/unison_thread/seat_reunion
w=$(mktemp -d)
python -m "$p.pair" "$w/exchanged.npz"
cmp "$w/exchanged.npz" "$d/exchanged.npz"
python -m "$p.compare" | cmp - "$d/results.json"
python -m pytest -q "$d"
~~~

Exact replay of the committed histories needs the original
numerical environment. The tests compare derived probabilities
with tolerance.
