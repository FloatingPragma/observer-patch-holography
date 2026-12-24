# One receiver can read a range from the wave front

[Plan](RANGE_PLAN.md) · [Reader](front.py) · [Records](front.json) · [Two matched regions](MOTION.md)

**On a prepared Hinge patch one home can recover which of two sides was repaired and how many contacts separate it from their reference home.** It uses only its own consecutive triples in cyclic order. It needs no initial index, absolute gain, second home, lookup table of ranges or earlier copy of the experiment. The controller supplies a quiet background and a line of receivers. Measuring physical distance or proper time this way is open. [Hinge](../README.md) is a candidate. The final law remains open.

## 2a · What the receiver does

For the three raw words $W_j$ form a prediction error on each lane,
$$
Y_j=W_j-12 W_{j-2}+70 W_{j-4}-972 W_{j-6}+6561 W_{j-8}.
$$
Require at least one zero error before the first departure. Call the only active lane on that departure 2, keeping cyclic order. Divide that error and the next two by its nonzero component. The two sides give
$$
(0,0,1),\qquad (0,0,\pm2),\qquad
\begin{cases}
(6,-2,24n-16)&\text{left},\\
(-2,6,24n-16)&\text{right}.
\end{cases}
$$
Keep only integer $n\ge2$ and report $8n$ contacts. Reject other readings. The report concerns the central reference home. The distance to the nearer launch endpoint is $8n-2$. A reflection interchanges the sides and leaves the range alone. A common signed gain cancels.

## 2b · What the three homes agreed on

The controller prepares the regular signs on a disk of radius 32 about 5055 using the first reports of a pilot. Frame changes reverse all three sides at a home. They preserve every vote. In the [field chart](FIELD.md) allow an extra frame sign for each parity of x and y on each of the two sets of homes. The three eight-bit patterns were 0, 215 and 51. The rest of the sphere needs no periodicity. The regular disk contains the entire part of the preparation needed for each reading.

On Level 5 reverse either tree link 4089–4094 or 4090–4093. The repair restores the original signs and adds one count at both ends. The reader does not get these labels. Each station reports both choices correctly on all three backgrounds.

| Home | Inferred contacts from 4095 | First disturbance | First complete decision |
|---|---:|---:|---:|
| 3855 | 16 | 14 | 16 |
| 4995 | 24 | 22 | 24 |
| 5055 | 32 | 30 | 32 |

The last two columns use local ordinals for scoring only. The homes have eight contacts between successive stations along the line. All three readers use the same release for each preparation. All 18 reports survive losing the first zero to four triples, cyclic relabelling and a common signed gain. Reversing the lane order exchanges the decisions. The three blanks, the five other single tree links in the three-contact disk on 14130181 and the two irregular openings give no decision at any receiver. These are thirty rejections. An irregular background defeats this reader even when the correct link was repaired. A [different spatial comparison](ERASURE.md) can still recover a launch count.

## Why the background cancels

Use the [packet recurrence](FIELD.md). In the regular signed frame the squared operator $B^2=(A^2+3I)^2$ is six plus the four axial double shifts minus the two diagonal double shifts. On the period-two background this is eight. The raw eight-step relation therefore has middle coefficient $-102+32=-70$. It holds for individual lanes too. In the [equal-lane launch space](MOTION.md#2a--can-a-pulse-keep-a-core-over-longer-regular-runs) the same shift relation acts on P and SP. Thus the background prediction error vanishes exactly. This argument uses a periodic extension only to calculate a finite dependence region. All reported words are from the whole settled sphere.

## Why the first three departures give the range

Write the two sets in the chart as A homes and B homes and use $A$ for the signed incoming matrix. Start with the left side joining the A home $p=(1,-1)$ to the B home $(1,0)$. The receiver is the A home $z=(2n,-4n)$. The two endpoints contribute at opposite parities. Put $t=8n$, $D=t-2$ and $L=D/2=4n-1$.

From p a shortest path must decrease the second coordinate on every pair of steps. It can add zero or one to x before taking side 2 back to an A home. If $f_l(d)$ is the signed count after l pairs at horizontal displacement d, the sign of the last pair is $(-1)^d$. Thus $f_0(0)=1$ with other entries zero, and
$$
f_{l+1}(d)=(-1)^d[f_l(d)+f_l(d-1)].
$$
Two iterations give $f_{l+2}(d)=f_l(d)-f_l(d-2)$. With $d=2n-1$ this gives
$$
a=f_L(d)=(-1)^n {2n-1\choose n-1},\qquad
f_L(d-1)=-a,\qquad f_L(d+1)=a.
$$
All shortest paths end on lane 2. The first raw disturbance is $w=3\cdot 2^{D-1}a$ there. From the B endpoint the shortest paths first go to p and then follow those same paths. Their raw result is $\pm2w$ on lane 2. Frame changes can alter the relative sign.

At t the other two lanes have also responded. For either such lane, eliminate the intervening return from the neighbouring B home. In raw units the result is minus twice the neighbouring raw sum at $t-1$ plus six times the sum at D at z, since that lane at D was zero and the outgoing sign at z is positive. The neighbours' shortest signed counts are $a-a=0$ and $a+a=2a$ by the same recurrence. Their sums are zero and $4w$. Thus the two lanes give $6w,-2w$.

To find the last lane, the raw sum at t divided by three has leading terms
$$
2^{t-1}A^t+9t\,2^{t-3}A^{t-2}
$$
acting on the unit launch at p. This follows by the sum recurrence with initial operators $I,A$ and next operator $2A$ times the last plus nine times the preceding one. Lower powers cannot reach z. In $A^t=(B-3I)^{4n}$ the leading $B^{4n}$ preserves both coordinate parities, while p and z differ in both. The next term contributes $-12na$, since $(B^{4n-1})_{zp}=a$. The raw sum at t is consequently $24nw$. Subtract the first two lanes to get $(24n-4)w$, then subtract $12w$ from the earlier disturbance in the prediction error. This gives the claimed last entry. The reflected link exchanges lanes 0 and 1 up to a common frame sign at each parity.

The derivation applies wherever the chart, settled source and background assumptions hold through the measurement. It establishes a range in the prepared graph and a local arrival relation. Waiting between exchanges remains free. There is no assigned conversion to seconds or metres.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge.packet_clock.front
~~~

The [hash convention](FIELD.md#replay) covers the pilot and released words. Each nonempty answer lists the side (left 0, right 1), reported range and the first complete prefix length.
