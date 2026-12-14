# Two sends on a continuing path

**Observer 12 first detects the tags at counts 3 and 67 when 0 sends at
0 and 64.** This holds on both [entropy preparations](../row_26/prompt_balance.md).
It survives retaining every first outcome and continuing the disturbed
path. With a second send at 128, first detection is at 131. These are
statistical comparisons across copies. A hit by itself cannot identify a tag.

**[The longer trial](long_tags.md)** keeps the first measurement and checks the return of a second tag up to 1,048,576 counts later on a 1% mixture.

[Protocol](tag_intervals.py) · [Joint frequencies](tag_intervals.json) · [Independent checks](test_tag_intervals.py)

## Two records per trial

Use the same simulated Level 1 follow-up, with the receipt's seed, manifest
and enrolled contacts. Each party counts continuing records from release,
including waits. The matched appointments alternate A (16–12), then B
(0–16). Preparation, horizon, alignment, external colours, readout and
the ability to continue after a local test are supplied.

1. At count 0 replace only 0's colour by a [random tag X](../consensus/volume_response.md)
   or a uniform blank. At 3, 12 records match or miss against X. Use
   the two projections P and I−P. Keep both branches with their original
   weights. A miss preserves coherence within the two remaining colours.
2. Continue A,B in their original order without restart or further tests.
   At n replace only 0's colour by an independent Y or blank. Both X
   and Y use the twelve rays uniformly. On each arm 12 tests Y, with
   no conditioning on the first outcome. Compare the two parties'
   labelled records afterwards.
3. Vary n and the final test time on fresh copies. Test earlier first
   arrivals on separate copies as well. In particular the double
   detection trial has no earlier marks. A control omits the first
   test altogether. Its path differs from a path with an unread mark.

Each setting has a blank arm for each send, including both blank.
In the receipt each frequency pair lists blank then tag. The joint
hit-and-match and miss-and-match frequencies use all attempts and sum
to the second match frequency. For the **two tagged sends**, the
unconditional match frequencies are

| 0 sends at | 12 first detects at | Reference | Uniform |
|---:|---:|---:|---:|
| 0 | 3 | .472636 | .493590 |
| 63 | 65 | .486441 | .496824 |
| 64 | 67 | .499509 | .499885 |
| 65 | 67 | .499509 | .499885 |
| 66 | 69 | .494624 | .498741 |
| 128 | 131 | .485775 | .496668 |

Every marginal blank gives 1/3. On either first arm, hit and miss
each contribute over .05 per launch to the second tag minus blank
contrast. For n = 64, omitting the test at count 3 changes the second
match to .498369 and .499618 respectively for a tagged first send.
At .0001 absolute error per marginal frequency, even these changes
exceed the .0002 comparison error. No sample size is inferred.

## Why the second arrival cannot disappear

After either first result let f be its probability and u the joint
weight of that result and an odd 16–12 swap just before the second
send. The [first-arrival effect](prompt.md) on this unnormalized pair
gives blank f/3, tag (5f+3u)/12. An initial A wait preserves u.
Before the signal has crossed B and then A, 12's marginal cannot
depend on the second arm. At first arrival the two branches together
therefore give a contrast of at least **1/12**, at any later emission
appointment with enough records. This uses independence of Y and
replacement of the sender, with no assumption of stationarity after
the first test. The checks also use a fixed first ray by colour
symmetry, apply the two swap factors independently and predict all
joint frequencies from f and u.

## What bounds a clock ratio

Suppose in addition that each sender interval is exact in calibrated
proper ticks, each first arrival lies in a common half-open bin
(k−1,k] in receiver ticks, and the two signals have identical total
propagation and apparatus delay in a common static comparison.
This includes absence of any lag change due to the first measurement.
For D receiver bins between detections and n sender ticks between
sends, the receiver tick rate divided by the sender tick rate obeys

    (D−1)/n < rate ratio < (D+1)/n.

The two unknown within-bin positions differ by less than one tick.
For equal proper tick units this rate ratio equals the stationary
lapse ratio N(12)/N(0). For n = 64 and 128 we have D = n, giving
1 ± 1/64 and 1 ± 1/128 respectively. No common time zero is required.

**Timing control.** The three sends at 63, 64 and 65 in otherwise
matched trials first register at 65, 67 and 67. A phase-independent
static delay from replacement, with a common receiver bin origin
relative to release across trials, would require a rate ratio strictly
above one and strictly below one on the two successive intervals.
The actual schedule waits for B. Replacement just before A or just
after A reaches the same B. Thus the conditional ratio test uses
matched visit phases, and extending it to the other phase requires
accounting for that wait. The path does not establish a proper tick,
a one-bin physical arrival detector, a static geometry or a bearing.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.tag_intervals"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_tag_intervals"
~~~
