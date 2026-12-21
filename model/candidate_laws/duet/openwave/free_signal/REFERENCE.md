# Learn the phase reference from earlier meetings

**2a · Can observers 6 and 15 recover a signed response without knowing
the prices or the hand rotation?** In the [same lottery](lottery.py)
they can. They use 88,304 separate trials to learn a direction at each
ready count and terminal setting. They set aside 2,644 trials on which
15 heard a face 9 question followed by a face 5 question, including
refusals. The signed response in that group is 4.14 standard deviations
above a sign-independent null. This analysis was devised after inspecting
the earlier results. Its calibration and test sets are disjoint, but
there are no new simulated shots.

[Reader](reference.py) · [Counts, calibration and variance](reference.json)

## What the reader receives

Supply the calibrated trail, its randomized sign $s$, a fixed double at
15, the opposite upper probe at 6 and a uniform four-way preparation
label $k$ at 15. Use the first jointly approved load question involving
either probe after the face 4 marker. Require it to be on 6–15.
Also require that neither observer sent out a reserve transfer before
then. A transfer flag suffices. Each started with seven halves and can
only gain before the meeting, so the earlier price gate is redundant
on these trials. Both signs can complete the strict contact.
The reader uses no amount, old seam, terminal bill, calibrated phase
constant or work label.

The two observers compare the following for each retained meeting.

* Home 15 counts its ready answers $n$, including its marker reply if
  ready, every ready reply on a joint refusal and the terminal approval.
  It reports whether it heard 9 then 5, with any number of intervening
  questions.
* The two homes agree on the terminal load setting $b$. Home 6 scores
  $Y=+1$ on tag 0, $-1$ on tag 3 and zero otherwise.
* The supplied label gives $Z=2Y i^k$. In every reference cell $(n,b)$
  sum $Z$ **only** on trials missing the address sequence. The receipt
  stores $n,b$, count, real sum and imaginary sum. Normalize that sum to
  a unit complex number $B$, taking zero for a missing or zero sum.

On each set-aside trial use $R+iU=Z\overline B$ from its own cell.
Compare the source sign with $U$ by scoring $I=sU$. A zero reference
scores zero. For a per-opening reading count all other openings as zero.
The primary score uses no release flag.

## What the comparison rejects

Under the null the sign has no effect on the retained tag distribution
at fixed unsigned history and preparation. The supply chooses the signs
independently and fairly. The two possible writings have the same
activation and price history before the terminal bill, since the face
contrasts reverse but their magnitudes agree. Thus neither matching nor
membership in a test group selects a sign. Conditional on the references
and the unsigned test observations the null sum $T=\sum I$ is a sum
of independent random signs times fixed $U$ values. Its variance is
$V=\sum U^2$ exactly. From $\cosh x\le\exp(x^2/2)$,

$$
P_0(|T|\ge t)\le\min(1,2\exp[-t^2/(2V)]).
$$

| Group | Meetings | With reference | $T$ | $V$ | $T/\sqrt V$ | Two-sided bound |
|---|---:|---:|---:|---:|---:|---:|
| Heard 9 then 5 | 2,644 | 2,632 | 292.47 | 4,995.26 | 4.14 | .000383 |
| Both released | 1,623 | 1,613 | 283.51 | 3,123.69 | 5.07 | .00000517 |
| Heard both without both releases | 1,021 | 1,019 | 8.96 | 1,871.57 | .21 | 1 |

Over **524,288** openings the primary effect is .000558 per opening,
with conditional null standard deviation .000135. The two subgroups
use release records after the primary comparison. Bounds are for the
individual fixed statistics, with no adjustment for exploratory choices.
The subgroups partition the primary group and give no independent repeat.

## Angle check after decoding

The [detector calculation](DETECTOR.md) predicts that before delivery
the mean of $Z$ has a direction fixed by $n,b$ and a magnitude that
depends on the unreported prices. The address sequence is necessary
for delivery, so all training meetings are early. After both releases
the predicted rotation is $s\theta$ with $\theta=5/18$. At fixed
unsigned history and learned reference write $a$ for the complex early
response times $\overline B$. Averaging over $k$, terminal tags and the
two signs gives

$$
E[R]=\Re(a)\cos\theta,\qquad E[I]=\Re(a)\sin\theta .
$$

Thus even an imperfect reference predicts zero mean for
$I\cos\theta-R\sin\theta$. Delivered meetings give .00021 ± .03443
in that direction, one sample standard error conditional on calibration.
Their measured angle from the two sums is .27811 radians. This tests a
phase relation on the declared apparatus. A response to the local
crossing bill and probe sign remains compatible with these records.
