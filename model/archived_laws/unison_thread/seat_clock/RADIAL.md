# What can one receiver infer from varying travel times?

**Receiver 0 can rule out two ways of reading elapsed time
from its appointment brackets.** If it retains the unit free
turn, there is a narrower positive result. We can give an
explicit central description of all the tested hand journeys
once the timing bounds have enough uncertainty. One radial
coordinate suffices. These measurements alone cannot select
three spatial dimensions.

[Two ordinary settlements](README.md) · [Forecast plan](RADIAL_PLAN.md)
· [Timing plan](SLACK_PLAN.md) · [Finite inequalities](Allowance.lean)
· [Replay](REPLAY.md)

## 1 · Which hands and which clocks?

In receiver 0's agreed delivery follow every hand, including
those held by singles. Continue at the other side of each
odd split that exchanges the loads. At each actual detector
the hand is read and reset. Keep every journey from a read
to the next read of this routed hand for which all closes
have complete comparisons to 0. Adjacent journeys share
their common event. A reset prepares a new hand response.
The path can include several resets without carrying the
same particle or even a charged load.

The [two frontiers](../seat_radar/README.md) for each event
are p, the last close of 0 with a contact path to it, and f,
the first close of 0 it can reach. Take the recorded peer
order through 97. Use hand settings only through the validated
forecast limit, 65 or 63. This is a comparison at seal, with
$\pi/(6\ln3)$ per active interval on each origin's reference.
No sign enters the selection or timing fit.

| L3 | Signs in prefix | After a prior read | Complete | Intervals | Connected trajectories |
|---|---:|---:|---:|---:|---:|
| 1963001 | 6,764 | 5,550 | 3,750 | 25,446 | 927 |
| 1973001 | 7,272 | 6,085 | 4,431 | 28,623 | 968 |

## 2a · Can the signs distinguish two explicit travel rules?

[Predictions](radial.py) · [Scores](radial.json)

Place 0 at the origin of a flat chart, one proper unit per
active step. Assign each other event an emission coordinate
$U=t-R$ and a return coordinate $V=t+R$ on that clock. Within
a run of k equal p values along the same hand, set
$U=p+j/(k+1)$ for positions j from 1 to k. Similarly use
$V=f-1+j/(k+1)$ for equal f runs. Rank within the prefix,
excluding 0's events. At 0 use $U=V$ equal to its label.
These choices preserve every selected central comparison.
They are timing hypotheses. They use data available after
delivery, including later appointments.

1. **Radial**. Take the straight leg with duration
   $\sqrt{\Delta U\Delta V}$.
2. **Transverse**. Allow a straight leg between two radii r
   and R in a plane. The squared duration is
   $\Delta U\Delta V-4rR\sin^2(\Delta\phi/2)$.
   Take the feasible duration closest to one. The reader
   constructs successive angles and checks the actual lengths.
   In these measurements every change from the radial rule
   reduces a duration greater than one to one.

Replace each free-turn duration by the corresponding value
before its contacts. Compare the sign at its read with the
registered unit-turn prediction. The forward calculation
propagates all hands together. The second starts at each
detector and uses inverse contacts back to the last reset.
The maximum probability discrepancy is below $4\times10^{-9}$.
Use the same conditional draws and adverse $10^{-7}$ probability
allowance as in the [common-rate comparison](README.md).
The four retrospective tests use $\log 400=5.9915$ as threshold.
The expected log ratios assume nominal turns and omit padding.

| L3 | Observed plus | Unit prediction | Radial log ratio, expected / observed | Transverse log ratio, expected / observed |
|---|---:|---:|---:|---:|
| 1963001 | 791 | 783.22 | 253.44 / 255.72 | 351.55 / 325.42 |
| 1973001 | 1,014 | 983.72 | 369.23 / 392.89 | 440.66 / 440.36 |

Both proposed clocks lose on each sphere. For example the
first radial rule predicts 797.21 positives on 1963001.
Its total looks plausible. Which measurements had which
signs distinguishes the clocks. Other timing rules remain open.

## 2b · How much timing uncertainty suffices?

[Bounds and placements](slack.py) · [Results](slack.json)
· [Integer coordinates](placements.npz)

Now assume precisely one proper interval on each hand leg,
including legs meeting at a reset. Keep 0 inertial. On other
events allow closed intervals
$U\in[p-h,p+1+h]$ and $V\in[f-1-h,f+h]$.
Minimize the common h per history. Permit arbitrary acceleration
and coincident locations. Keep only central comparisons and
the individual hand paths, including shared endpoints.
There is no requirement to reproduce the appointment order
between other trajectories, the pulse locations or the angles.

| L3 | Necessary h | Constructed h | Trajectories failing at h = 1 by a pair alone | Minimum h if stationary |
|---|---:|---:|---:|---:|
| 1963001 | ≥1.40296855 | 1.4032 | 21 | 2.5 |
| 1973001 | ≥2.24341649 | 2.2436 | 60 | 3.5 |

**Lower bounds.** By the [flat segment bound](../radial/Radar.lean),
increments u and v of U and V over n proper units satisfy
$uv\ge n^2$. On 1973001 the same hand at 1027 has $(p,f)$
equal to $(1,18)$ on 7 and $(2,25)$ on 16. Thus
$(2+2h)(8+2h)\ge81$ and $h\ge(\sqrt{90}-5)/2$.

On 1963001 take 422 at 27 and 28 and 428 at 33. Their
brackets are $(20,36),(20,38),(21,40)$. Write $(u,v)$ and
$(x,y)$ for successive increments. Then $u+x\le2+2h$,
$v+y\le5+2h$ and $y\le3+2h$. This requires

$$
2+2h\ \ge\ 1/v+25/y\ \ge\ 1/2+25/(3+2h)
$$

in the range of interest $0\le h\le 1.5$. Indeed using the
full return budget makes the lower bound smallest, and
$1/(5+2h-y)+25/y$ decreases up to the allowed endpoint.
Thus $h\ge(\sqrt{409}-9)/8$. The [Lean proof](Allowance.lean)
uses rational tangents to verify both decimal lower bounds.

**Construction.** Stationary tracks have constant offsets
$U-i,V-i$ from the label i. Intersect the allowed offset
intervals separately, fixing both offsets at zero if the
trajectory visits 0. Their maximal required widening gives
the stationary column under closed endpoints. At the smaller
constructed widths, 188 and 23 trajectories require motion.
For these use linear chords above $1/u$ to search for a
placement. An independent integer check verifies every bracket,
axis event and product at scale $10^6$ on every trajectory.
No solver status is accepted as a feasibility certificate.

For a leg with $uv\ge1$ set $d=\sqrt{1-1/(uv)}$.
Use increments $(u(1-d),v(1+d))/2$ then
$(u(1+d),v(1-d))/2$. Both pieces have proper length 1/2.
The midpoint lies outward of the mean endpoint radius.
This realizes the clock on one radial half-line. The detour
is supplied. This construction preserves the nominal sign
predictions by design. It makes no new prediction for what
drives the motion.

### A conditional reversal

[Follow-up](motion.py) · [Counts and signed readings](motion.json)

At the constructed widths, 102 and 6 paths respectively
must increase radius somewhere by the following test.
36 and 1 must decrease it. Some satisfy both tests.
If $\Delta U<n$ over n intervals, $\Delta V>n$, forcing
an increase. Interchanging U and V forces a decrease.

On 1963001 home 1211 at 29, home 1214 at 38 and home
1208 at 52 all read minus. Their brackets are
$(21,38),(26,50),(42,60)$. For any feasible $h<1.5$
the first leg has $\Delta U\le6+2h<9$, the second
$\Delta V\le11+2h<14$. The middle radius must exceed
both others. This excludes one straight inertial trajectory
through those three events in the stated reading. All three
are singles, with intervening reads and resets. The result
depends on joining those segments. At h = 2.5 the stationary
construction covers the whole history in this selection.

The allowance is inferred under a hypothesis. An independent
measurement of delays, repeated bearings and a freely tracked
body are still needed. These comparisons cannot identify
a force, a common expansion rate or a gravitational source.
