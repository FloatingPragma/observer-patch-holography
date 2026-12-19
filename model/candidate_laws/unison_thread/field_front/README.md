# A field response in two steps each way

**On L2-117093 the first changed closing reports link the same
two homes, 131 and 53, in two active steps each way.** The first
movement change at 53 comes ten steps after its first changed
field reading. One receiver can distinguish the relative timing
of two field instruments over the full surface. The local first
changes are far too weak to resolve that way.

[Plan](PLAN.md) · [Detector comparison](ALIGN_PLAN.md) ·
[One history](SINGLE_PLAN.md) · [Matched results](results.json) ·
[Single scores](single.json)

## 1 · 2b · The events

Use the four [original Thread settlements](../field_return/README.md).
Homes 0, 319, 281 and 53 agree on all delivered active readings.
The comparisons below use the reports of individual origins,
including those of 131, received at seal. Each origin counts
$\pi/(6\log3)$ per active write. These are controlled comparisons.
No single history contains both preparations.

| Write | Origin | Recorded event |
|---|---|---|
| 2 | Launch ring including 131 | A and B cancel the same pair along complementary arcs. Six gains differ. The final loads agree. |
| 4 | 53 | Closing differences on edges 222 and 224 first reach −0.016597 and +0.016597. |
| 14 | 53 | The order changes which neighbor takes the extra unit, 134 in A and 61 in B. Swapping the offers on 222 sends the A unit to 61 in AX and leaves the B choice unchanged in BX. |
| 16 | 131 | A minus AX first changes the three closing reports by −0.005144, +0.014901 and −0.009757. |
| 17 | 281 | Its own first response is later. The largest change is 0.000764. |

The [earlier audit](../field_return/audit.json) gives the first
times for 53, the launch ring and 281. Here we check every edge,
which members of the ring can first reach 53, and how local
and pooled detector timing compare.

At 53 the local words alone agree in A and B throughout 78.
The appointment list identifies the partner that changed.
Until write 14, no edge gain differs after the launch.
The [closing readings on 13](../field_return/README.md)
predict the order and hence the change of destination with the
recorded offers. A changed reading on 4 does not by itself make
the movement inevitable. On the return A and AX send the unit
out on 14 and bring it back on 15. Throughout 78 there is no
difference in the appointments, words or transfers at 131 or 281
between these arms. Registering the reply required no movement
at either home. B minus BX vanishes on every gain and closing
report, so the comparison $(A-AX)-(B-BX)$ also isolates the
conditional effect of the reply.

## 2a · The earliest closing change

The preparations keep the same first turns. A changed transfer
can change the closing meter on its own edge on the same write.
Each later force update depends only on rings touching that edge.
For a signed gain difference first entering on edge $e$ and
label $s$, its earliest possible effect at $f$ is $s+d(e,f)$,
where one step joins edges on a common ring. Take the minimum
over all actual gain differences. Induction on updates proves
the lower bound for these recorded transfer paths. Different
paths can introduce new sources at later labels.

The [reader](read.py) checks both endpoints of every gain and
compares two constructions of this support, one from the ordered
loops and one from the shared corners in the delivered chart.
Distances from launch edges to the two reply edges are:

| Launch edge | Homes | To 222 | To 224 |
|---|---|---:|---:|
| 52 | 128, 280 | 3 | 3 |
| 211 | 130, 281 | 3 | 3 |
| 394 | 280, 283 | 3 | 3 |
| 398 | 128, 131 | 2 | 2 |
| 399 | 281, 283 | 3 | 3 |
| 400 | 130, 131 | 2 | 2 |

Only 398 and 400 can contribute to the first closing changes at
53. Both belong to 131. This is a distributed launch. No arm
changes 131 in isolation.

No closing changes precede support. At a numerical cutoff of
$10^{-12}$ all 480 first changes in each direction occur at
the earliest allowed write. At $10^{-7}$ only 356 outward
and 288 returning changes clear that cutoff on the first
possible write. Twenty-three outward changes remain below it
through 13. Both named endpoints retain their times even at
$10^{-5}$. The full surface forecast agrees with the measured
closing contrasts to within $2\times10^{-14}$.

The closing reports share the same detector errors across arms.
The first changes become visible because these errors cancel.
With independent errors the first local three-edge separation
would be only 0.00958 standard deviations at 53 and 0.00757
at 131 for a difference between two runs. The independent
opening averages one write later give projections of −1.88
and +1.20 in those directions. Neither identifies the first hit.

## 2a · Do two separate instruments agree on the label?

For each oriented ring form
$I=(2\Im\mathrm{tr}_3-3\Im\mathrm{tr}_2)/5$ from the
recorded complex traces. Let $K$ have an entry $-2/m$ on a
forward traversal of a length-$m$ ring, $+2/m$ on a backward
one and zero elsewhere. The [central force identity](../../unison_loom/BALANCE.md)
comes from taking the skew part and removing one fifth of the
total trace in each diagonal entry. The change of the mean
electrical report on a write is the recorded signed gain $f$
plus $K$ applied to the mean loop combination.

**Matched closing measurements.** Thus the change in closing
contrast minus the gain contrast predicts the observable part
of the loop contrast on the same label. Invert only the 161
directions seen on the full chart, or the two seen on the
three edges at one home. The independent loop errors have
variance $78/25$ per contrast direction after 2. On writes
15–77, the full A minus AX midpoint scores are +8.44 and
+9.56 against registrations displaced by one write in each
direction. B minus BX on the same directions gives −0.92
and −0.77. At 131 only, the first two scores fall to +1.78
and +0.06. The full outward scores on 4–13 are +0.49 and
+2.03. The early local separation is small in both directions.

**One A delivery at 281.** A second [reader](single.py) never
uses a matched closing difference. Let $O$ be the mean of the
two opening reports. For a possible offset $j$ form

$$
 R_t(j)=O_{t+1}-O_t-f_t-KI_{t+j}.
$$

Under that registration the residual is centred for any
underlying waveform. From write 3 the experiment uses fresh
opening-average and loop errors independent of the offer
differences, priorities and gains. The schedule does depend
on closing measurements, so replacing $O$ by closing reports
in this argument would need a separate check.

For consecutive labels the covariance is
$3L\otimes 1+(39/25)1\otimes KK^T$, with identity matrices
in the other factor and $L$ tridiagonal with diagonal 2
and neighbors −1. For each shift use the predicted difference
$K(\widehat I_t-\widehat I_{t+j})$ from the measured first
contrasts and gains only. Whiten the direction and residual
by this covariance and take the projection onto the normalized
direction. A second calculation uses a sine basis and direct
linear solves. Both include the reused openings.

| A history, full surface | Earlier label | Same in that direction | Later label | Same in that direction |
|---|---:|---:|---:|---:|
| Writes 4–13 | 12.42 | 0.31 | 12.09 | 0.22 |
| Writes 15–77 | 20.98 | 0.71 | 20.44 | 0.41 |

These are conditional residuals in units of detector error.
The two shifts fail the comparison. The scores at 131 on 16
alone are −0.28 and +0.46. The full-surface test includes
other activity. Restricting it to the difference A minus AX
on 15–77 still gives +11.20 and +10.32, using two histories.
These are retrospective tests and the scores reuse data.

For a supplied linear interpolation between the same and
adjacent loop labels the score is $(1-\lambda)Z_0+\lambda Z_j$
with variance at most one by the triangle inequality. On the
full A return window it reaches three errors by fractions
0.113 and 0.130. This limits a specified **meter offset**.
It does not bound flight time or an overall delay common to
both meters.

## 2b · What distance is determined?

On the reference labels the round trip at 131 spans 14
increments. The field change to the reply at 53 spans 10.
Subtracting leaves four increments. At equal calibrated rates
the round-trip response divided by two is **two intervals**.
This identifies a timing comparison between actual detector
changes, conditional on counting those events as the endpoints.

Suppose one increment has duration $a$ at 131 and $b$ at 53.
In a stationary interpretation with symmetric physical flight
time $R$ and total remaining latency $h\ge0$ after removing
the ten increments at 53, the records require

$$
 2R+h=14a-10b.
$$

With $a=b$ every $R$ between zero and $2a$ fits by an appropriate
choice of $h$. Identifying the closing response with an immediate
optical arrival would set $h=0$. The separate meter check does
not establish that identification. The mechanical and field
comparisons can use the same delay if they include the observed
waiting interval. There is no measured mechanical round trip
between these homes. The [paired hand experiment](../paired_clock/README.md)
uses different stations and preparations. Its residual latency
bound cannot be inferred here. No physical length, mass or
gravitational rate follows.

## Replay

The checked [packet](../field_return/packet/hashes.json) suffices.
No fresh settlement is needed.

```sh
p=model.candidate_laws.unison_thread.field_front
python -m "$p.read"
python -m "$p.single"
python -m pytest -q model/candidate_laws/unison_thread/field_front
```
