# Why two early responses have different causes

**One response disappears when the same home receives the same random
draw. The other survives through a sequence of recorded exchanges.**
Both are early relative to propagation by the source loop alone. Neither
is an isolated early arrival from that loop.

[Audit plan](MATCH_PLAN.md) · [Settlements](matched.py) ·
[Independent replay](coupling.py) · [Tests](test_coupling.py) ·
[Timing comparisons](repeat.json)

## 1 · Match the intervention

On L1 Latch openings 202612913–918 the same stream of random numbers
can give different draws to the same detector. The [sharp read](../../../unison_knot/memory.py)
uses one uniform per home asked to read, in increasing address order.
Adding a read moves every later draw by one position.

The [addressed comparison](matched.py) keeps each control draw at its
original home and active write. New reads use a second stream indexed
by write and home. The control read mask follows from the load words
before the current hand draws. Conditional on both histories up to
that point, the next required control uniforms are fresh. Selecting
distinct positions and filling the other sites with independent
uniforms preserves the sampling rule, including the order of joint
measurements. It changes the pairing of trials.

The audit reconstructs both sets of inputs from load words and stream
indices. It replays [the full law](../../law.py) without an instrument
hook and compares the complete settlement digests. **All 94 runs in
each archive match.** The six unchanged controls agree across archives,
including seals. The input audit uses the preparation seeds. Only
delivered records enter the measurement comparisons.

## 2a · Home 49 on 202612917

Exchange the two offers at contact 55 or 71 on write three. This adds
a read at 18 or 14 respectively. Reconstruct the hand that starts at
51, crosses 85 to 49 and is first read there on three. The unpaired
path, port turns and link give the same plus probability **0.30172070**
in the control and all four comparisons.

| Preparation | Read rank at 49 | Uniform | Recorded sign | Next partners of 49 | Gain on 12 |
| --- | ---: | ---: | ---: | --- | ---: |
| Control | 16 | 0.80105977 | − | 51, 46, 69 | −1 |
| Either swap, stream | 17 | 0.14426437 | + | 46, 69, 51 | 0 |
| Either swap, addressed | 17 | 0.80105977 | − | 51, 46, 69 | −1 |

The [priority](../../../unison_reply/law.py) of 49–51 changes from
0.95876 to −0.04124 when the sign flips. The other two priorities
stay zero. Home 49 then meets 69 at contact 12 before receiving a
unit from 51. This changes the gain on 12 in write four.

Set the first active loop reading to $t=0$, so write $w$ reads loops
at $t=w-1$ and its gain can affect those loops at $t=w$. The common
proper period $\pi/(6\ln3)$ is conditional. Compare all four loop
components after delivery, with maximum absolute change above
$10^{-10}$. The same times hold at $10^{-12}$ and $10^{-8}$ here.

| Source → vertex | Supplied angle | First t, stream | First t, addressed |
| --- | ---: | ---: | ---: |
| 55 → 23 | 90° | 4 | 6 |
| 71 → 2 | 90° | 4 | 6 |

At $t=4$ the only changed gain that can reach these respective
readings is on 12. Its [local phase response](PHASE.md) predicts all
four differences within $10^{-11}$, including the largest changes
0.23919 and 0.22416. With addressed draws the differences at four
are exactly zero. The earlier readings came from a different random
input to home 49.

## 2b · A surviving sequence on 202612914

The write-three swap at 39 changes the ending loads of 13 and 33
from (1, 2) to (2, 1). In both couplings the following contacts occur
in this order along the local records.

| Write | Contacts | Homes along the dependency |
| --- | --- | --- |
| 4 | 35, 36, 78 | 13 → 10 → 36 → 39 |
| 5 | 80, 40, 44, 105 | 39 → 38 → 77 → 57 → 59 |

At 78 both loads are two. This prevents the control's transfer
and leaves home 39 with two. The four write-five contacts have
identical offers in the compared arms. In the control all four
compare two singles. After the swap the extra unit moves at each
contact, changing the gain at 105 from 0 to −1. Their appointment
slots establish this sequence before the write-five sign draws.

At $t=5$ vertex 28 sees a maximum change of 0.22398. Only gain 105
can have reached this reading. Its local phase predicts all four
component changes within $10^{-11}$ under both couplings. This is
an actual dependence over ordered contacts. The clock does not
measure elapsed time between contacts in the same write. The
[separate intervention on five](PATH_PLAN.md) tests that interval.

## What changes across the survey

Among 52 late swaps, 877 home comparisons have a read in both arms
on the intervention write. The stream changes 121 of these signs.
Addressed draws change zero. The 62 differences in which homes read
remain. This tally covers only that write.

Propagating each possible competing gain forward through incident
loops gives the following counts across 2,184 source and vertex
comparisons. The last three columns count eligible individual
detectors at the [specified deadlines](PLAN.md).

| Coupling | Early | Missing | Isolated at first hit | 72° at 4 | Far at 7 | 108° at 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Stream | 132 | 18 | 1,433 | 72 | 14 | 67 |
| Addressed | 58 | 35 | 1,532 | 72 | 17 | 75 |

Early means before the original gain alone could arrive through
loop updates. All early readings admit a competing gain. A shared
account of the timing must also explain the appointment sequences.
This comparison cannot establish a universal speed or a path through
the interior.

Run the complete replay from the repository root.

~~~sh
python -B -m model.candidate_laws.unison_latch.light.windows.coupling
~~~
