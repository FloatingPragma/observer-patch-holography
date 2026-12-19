# What the released hands predict

[Law](README.md) · [Primary reader](reader.py) ·
[Second reader](audit.py) · [Scoring](score.py) · [Replay](REPLAY.md)

## 1 · Follow a hand, including the last contact

At each active label use the previous closing readings and
the actual appointments to check contact order. Rebuild each
transfer from both endpoint words. An odd split with a change
exchanges the two hands. A vacancy and double meeting one
another cancel without a swap. Continue through any remaining
operations on that write. In L1-1481001 the hand from 46
cancels at 46 but reports at 47. The [test](test_reader.py)
would catch using the cancellation address.

Track every opening discrepancy through its first release.
Count distinct earlier active labels with at least one swap
while charged. Require two such labels. Label the track
ambiguous if it met its own kind before cancellation.
Neither eligibility nor the forecasts use sign values.
The first reader moves all hands at once. The second
independently walks each path from the other delivery.

For each report let $u,v$ be the two contributions to the
positive detector amplitude. The full probability is
$|u+v|^2$. At the end of the last earlier moving write, a
reset replaces the hand by PLUS. Dephasing removes the
cross term, giving $|u|^2+|v|^2$ at release since all
subsequent rotations preserve the blocks. The fair control
gives probability one half. The controls predict the same
signs at the same appointments. They are calculations,
not observations of other worlds.

## 2a · Scores and failures

Sum the log probability of the actual answers under full
retention divided by the corresponding probability under
a control. For a lower bound subtract $10^{-7}$ from each
numerator and add it to the denominator. Reverse that for
the upper bound. This treats numerical agreement as a
tolerance, without proving an interval bound for all machine
implementations. Given the settings and independent Bernoulli
draws, a likelihood ratio has expectation one under its
denominator. Markov's inequality and a union bound give the
thresholds in the plans. Matched deliveries, overlapping
selections and shared paths add no independent trials.

### First eight starts

The [original test](PLAN.md) required two independent
reconstructions over the whole history. It **failed** that
requirement. The [first report](first.json) preserves the
disagreement. In L2-1482002 it reaches 0.319131 at label
170 and in L2-1482003 it reaches $1.74\times10^{-7}$ at
96. Both scores and the first panel's pooled decision are
withheld. The other six retain their individual comparisons.

The primary reader uses the trigonometric port formula, a
prefix and suffix calculation of the loop derivative and a
scaled Taylor exponential. The second uses the native link
initialization, cyclic gradient and Hermitian diagonalization.
They follow the same events. In a [diagnostic](diagnostic.json)
sharing the second link recurrence while keeping different
path readers, the maximum difference falls below
$4.7\times10^{-15}$ across all 422 releases. This localizes
the sensitivity to link reconstruction. It cannot validate
the two independent long-time calculations. The issue is
important for any forecast requiring detailed old phases.

### Four new L2 starts

The [next plan](PREFIX_PLAN.md) kept the original calculations
and fixed a window of 22 active labels **before** generation.
All four histories pass the gate inside the window. On the
last two the maximum difference outside the window exceeds
$10^{-4}$. Here and below only the window enters the scores.
Each column gives a log ratio against the named control.
The two-sided family threshold for [this panel](prefix.json)
is $\log 10800=9.2873$.

| Start | All active writes | Eligible | Plus | Reset | Dephase | Fair |
|---|---:|---:|---:|---:|---:|---:|
| 1492001 | 29 | 28 | 6 | 9.110 | 1.706 | 8.879 |
| 1492002 | 24 | 28 | 6 | 12.588 | 0.367 | 6.779 |
| 1492003 | 138 | 36 | 5 | 10.230 | 1.022 | 12.937 |
| 1492004 | 133 | 34 | 10 | 13.057 | 2.939 | 9.997 |
| External pool | | 126 | 27 | 44.985 | 6.033 | 38.592 |

The reset comparison succeeds in three individual histories.
On paths without like encounters it succeeds in 1492002 alone,
at 9.926 on 15 signs. Even pooling leaves dephasing open.
None of the four observers reads the external pool.

### One new L3 start

The [third plan](PHASE_PLAN.md) names one question, full
retention versus dephasing on **all** eligible signs at
1503001. The two-sided 1% threshold for that question is
$\log 200$. The [receipt](phase.json) gives the decision under
`primary`. Its `groups` block also shows the earlier multi-test
cutoff for comparison. At that stricter cutoff the dephasing
comparison would remain open. There is no pooling.

| Selection | Signs | Plus | Reset | Dephase | Fair |
|---|---:|---:|---:|---:|---:|
| All eligible | 150 | 42 | 43.930 | **7.746** | 26.020 |
| Without like encounters | 57 | 13 | 23.159 | 5.712 | 16.635 |

Only the bold entry decides the third test. Across all 272
active writes there were 358 releases. Six initial discrepancies
remained at consent. Outside the window, two independent
calculations first miss tolerance on a release at label 99
and reach maximum disagreement at 161.

### A separate absolute check

Home 0 can also compare the predicted number of positives to
the total it saw. [Count calculation](counts.py) · [All five
short-window histories](counts.json). For each model multiply
the polynomials $(1-p_i)+p_i z$. The coefficient at $z^{42}$
is the probability of that total. For the retained model the
expected count is 29.16, and for dephasing 29.20. The doubled
smaller tail is 0.00783 and 0.01157 respectively. The reset
forecast gets the count close at 42.68 yet misses which signs
are positive.

Divide each likelihood by its probability of 42 positives.
Any common multiplier of the odds within a model cancels,
since every allowed pattern has the same number of positives.
The conditional log ratio is 8.068 in favour of retention over
dephasing. This calculation was chosen after seeing the excess.
It diagnoses the comparison and carries no additional decision.

### Independent count and placement checks on a second L3 sphere

The [plan](CONFIRM_PLAN.md) was frozen in `e721af604` before
the new opening. [L3-1513001](confirm_view/manifest.json)
reached consent after 4,518 active writes and 188 strict repairs.
Home 0 sealed at 4,566 and home 1279 at 4,562. Both complete
executions and their alternate legal service replays matched.
One initial discrepancy remained at consent. It has no release
reading. The [export](confirm_view/hashes.json) and [reproduction
commands](REPLAY.md) distinguish the evidence for the selected
reports from the complete run.

Of 376 releases, 314 occurred through label 22. Of these, 114
had charged motion on at least two earlier writes, including
34 without like-charge encounters. Both readers agree within
$1.83\times10^{-14}$ on the window. The first later failure
above the $10^{-7}$ allowance occurs at label 98 and the maximum
discrepancy over all releases is 0.474 rounded.

| [Frozen comparison](confirm.py) | [Observed](confirm.json) | Decision |
|---|---|---|
| Positive count under retention | 19 against 25.36 expected, doubled smaller tail between 0.137240 and 0.137242 | Compatible at 1% |
| Locations given the positive count | Log likelihood ratio between 4.21186 and 4.21194 in favour of retention | Open at $\log 200$ |

The unconditional log ratio is 3.789. The pattern preference
has the same direction as before. **The fresh test does not
repeat the earlier threshold crossing.** The count deviation
changes sign. Neither result resolves the earlier calibration
warning. No pooling or selection of a shorter interval follows.
[Independent checks](test_confirm.py) use a separate convolution
and compare the conditional bounds with enumeration. The
[prefix check](test_prefix_visibility.py) removes every later
report in turn on both L3 histories.

## 2b · Limits

All comparisons use the same sign instrument and fixed reference
clock on a specified sphere. The apparatus law provides the
independence assumption. Deterministic generator seeds allow
reproduction. The shared records verify which events were
compared. The sign pattern separates two models of carried
memory on this preparation. It gives no direct test of
a force on another carrier.
