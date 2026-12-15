# The same directions from three local records

**The [directional order](directions.md) also follows with the
ordinary A B schedule and three lower flags.** No staging or
reorientation of the detector is needed. The observers must keep
the history. Averaging over the history tests a different property.

[Three-home monitor](../../row_28/local_gain.md) ·
[Repeated returns](../../row_28/return_limit.md) ·
[Joint rates](monitored.py) · [Independent checks](test_monitored.py)

## 2a · One apparatus for both fields

Use the [same six homes](README.md) at the same two exterior settings.
On fresh copies, after every complete A B sweep, 0,2,3 record
whether each holds a lower. Keep alternatives within each answer
coherent. Write 0 for 000 and 7 for 111. At a preset stop read the
odd sign on 02 once. Keep the unmatched count, the matching even
count and the matching odd count. The observable for a word is
the joint event of that word and an odd result. Use all trials
as denominator. The word and the stop are specified independently
of the launch setting.

The [short returns](../../row_28/return_limit.md) give the following
dictionary. Each block ends at 000. With three lowers that fixes
the entire lower pattern. Continue on the same material.

| Records | Turns on the launch slots in time order | Probability at f=0 | At f=−1 |
|---|---|---:|---:|
| 0 | a | .125227 | .125025 |
| 70 | a then b | .015568 | .015619 |

Here a turns 0,2 and b turns 2,3, with the original slot names.
At the first A, 02 holds neutrals and 45 holds lowers. If B
transfers no lower, the first row follows. If B transfers all
three, 02 holds lowers and 45 holds the original slots 2,3.
The next A therefore turns those slots. The next B must transfer
all three back to obtain the second row. Each mixed contact has
the same electric difference for an upper or a vacancy. All
factors apart from the two neutral turns are scalars on the
launch alternatives. Given the three isolated transfer probabilities
qᵢ of the first B, the two word probabilities are ∏(1−qᵢ) and
(∏qᵢ)². Both are positive and independent of the preparation.
The [checks](test_monitored.py) compare these expressions with
the complete 60-word propagation including electric phases.

## 1 · Why the same cone follows

Each 0 applies a up to a nonzero scalar. The history 00070
(three 0 returns then 70) applies a four times and b once.
Four a turns are the identity up to a common phase. Thus every
finite sequence of the two booked turns has a history with
strictly positive probability. The angular density proof applies
without having to choose the next contact.

For a concatenation w let p_w be the product of its block
probabilities. The joint odd rate is

    j_w = p_w (m + n_w·r)/2.

Consequently comparing **unconditional** j_w for all these
histories gives precisely Δm ≥ |Δr|. The sign of a difference
never requires dropping a trial. Allowing all further fixed
single-copy clicks which vanish on the uniform reference cannot
refine this order, since their effects act on the same two
difference modes and are positive. Allowing a different reference
or a click on the uniform slot can change it.

The [centred weight](../../row_28/local_gain.md) and the orientations
are accessible from the same kind of reports. The material returns
supply the rotations. This statement concerns the set of possible
records. It gives no uniform lower bound on the frequency of a
long word.

## What happens at a finite stop?

There are 142 nonempty concatenations of 0 and 70 through nine
sweeps and 45 distinct directions. This family omits other flag
histories. Choose u to be the direction of the ten-sweep record
`7070700070`. Use the integer rotations of the [two-turn test](directions.md).
The largest dot product n·u among the shorter records is exactly
841/1024. The extra direction has n·u=1.

As a designed control, start at (m,r)=(.5,0) and change it by
.4 times (.91,−u). Both inputs are interior. The conditional odd
difference is .2(.91−n·u). It is positive on the entire shorter
family and −.018 on the extra word. The joint differences have
the same signs under the proved common match probabilities. This
excludes identifying the order on this finite family with the
unrestricted order.

The extra word matches with probability about 9.21 × 10⁻¹⁰ or
9.30 × 10⁻¹⁰. Use stream (4077605815, |f|, 4) and independent
banks of 2⁴⁸ synthetic trials per word and input. Draw the match
total N and the odd count among matches. Bound the conditional
rate given N by the [same simultaneous formula](depth.md) with
N replacing the number of trials. Zero matches give no estimate.
This is valid because the bound holds conditional on each positive
N. Counting both match and conditional rates adds 1,144 marginals,
for 22,794 within the family budget of 65,536. The following
bounds include the allowances on both conditional means.

| Field | Fewest matches | Shorter differences above | Longer difference below |
|---:|---:|---:|---:|
| 0 | 258,898 | .0140 | −.0061 |
| −1 | 261,728 | .0133 | −.0076 |

**2b · Timing.** Ten sweeps take twenty continuing records per
home before the sign test. The first detector at a given stop
and the inverse frequency of its selected history measure
different things. Neither count identifies proper time. The
[delivery comparison](front.md) also supplies two preparations
with identical joint odd rates at every such history and
different first visible charge responses.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_02.recorded_transfer.monitored --raw
~~~
