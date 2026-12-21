# Changing the return rate after departure

**Two quiet questions at 0 change both the return probability and
the expected work on 6's next tick.** No reserve, load or seam
changes during either question. Accepted holds change by exactly as
much as returns. This is a detector control for [recoil](../RECOIL.md).

[Native branch calculation](admission.py) · Duet L0 · 1 and 2a

## Which records to compare

Start with one double or vacancy at 0, singles elsewhere and blank
seams. Give 0 and 6 four units each, 15 and 16 three and a half each,
all others three. Use ray 2 at 6 and ray 4 elsewhere in the native
frame. Match a moving load comparison 0→6 on both homes' first
question, with both ready, work answer 1 and phase tag 2 at 0.
Here 2 names the triplet z axis. The check follows that axis if the
two equal-score columns exchange labels. Both have 3.5 units left.
The sign has moved to 6.

On 0's next two questions match two approved load comparisons with
4, also 4's first two questions. Both homes are singles. Fix the
first setting at 1. Separate the two equally likely second settings,
0 to reverse the turn or 1 to repeat it. Every earlier answer,
including approval on the second question, has the same distribution.
The ray at 6 is untouched. Repeat with 1 in place of 4 as a control.

**Direct test.** Match 6's next question after launch to 0's next
after both turns, a common load question. Require 6 ready. Retain
both settings and both replies at 0. A return restores one unit to
the two reserves together. An accepted hold costs zero. Each has
probability $p/2$ where $p$ is 0's ready probability on that question.
The rest are waits at 0.

**All directions.** Use a separate match with 6 waiting on that
common question. This puts both turns before 6's next tick in the
shared records. Keep both settings and both replies at 0, including
any tick there. The wait at 6 blocks the action. Score 6's first
subsequent ready answer on any question. Keep every intervening
wait at 6. Require 6's next three questions after scoring to be load
questions with 0, 15 and 16 in order, regardless of settings or
answers. Through its marker each peer must have had only questions
shared with 6, except for the two quiet questions at 0.

| Two turns at 0 | $p$ | Direct refund | Return on 6's tick | Mean seam cost on that tick |
|---|---:|---:|---:|---:|
| With 4, reverse | .855336410 | .427668205 | .067390141 | .081734648 |
| With 4, repeat | .848040016 | .424020008 | .066815274 | .082309515 |
| With 1, either | .855345327 | .427672664 | .067390844 | .081733945 |

## Why the directional difference is fully predicted

Starting from tag 2, the first ready filter preserves the ray. On
the triplet let $g=(0,1,1)$, $r=\exp[(g-3.5)/16]$ and
$D=\operatorname{diag}(\sqrt r\,\exp[-ig/16])$. For the positive
port turn $U$ at 0, form $v=U^\dagger D U e_2$ to reverse or
$v=U D U e_2$ to repeat. Then $p=\sum_i r_i|v_i|^2/\|v\|^2$.
Port 5 with 4 mixes scores. Port 1 with 1 preserves them.

The diagonal filters on a blocked question preserve the mean
score populations when both replies are summed. This holds at
the common wait and at every further wait at 6. On the scored tick
each moving setting has weight $13/165$ before peer approval, as
does each hold. All three directions are affordable. Each onward
peer has ready probability $q=\exp[(\gamma-3.5)/16]$. Hence
each onward transfer has probability $.074562395$ in all arms.
Each costs one unit while a return refunds one. The single written
edge gives at most unit face contrast, so no face can pay here.
Reserve transfers leave seams unchanged. Mean seam cost is
$13(2q-p)/165$. The two launch signs give the same comparison.

These are calculated conditional probabilities in the free lottery.
At each prescribed question divide its proposal weight by the chance
of touching any home with a pending requirement. During the wait
sequence write $\alpha$ for the probability of touching 6 given a
touch to any of 0, 6, 15 or 16. The upper hand at 6 keeps rate $q$,
so the chance of reaching the scored tick before an unmatched touch
is $\alpha q/[1-\alpha(1-q)]$. Subsequent marker weights depend
only on addresses. With 4 each setting group occurs about
$2.16\times10^{-6}$ per opening directly and $4.04\times10^{-12}$
with all markers. No sample resolution is claimed.

The comparison distinguishes a reserve-only account. Local detector
readiness accounts for the full directional change. The work contrast
of .000574867 per tick supplies no independent momentum or inertial
mass. Run the following from the repository root.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.admission
~~~
