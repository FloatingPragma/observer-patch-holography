# How much time could the detour cost?

**Fewer than 0.0081 nominal periods** on the calibrated six-write
return, assuming a repeatable deficit and the same clock response
outside that window. If the hand measures proper time and interior
clocks run no faster than the wall, this permits a one-way optical
distance below **0.156**. The earlier radar interpretation needs
more than **0.647** even with uncertain radar positions. Those
assumptions cannot all hold.

[Short plan](DETOUR_PLAN.md) · [Long plan](FAR_PLAN.md) ·
[Reader](travel.py) · [Intervals](travel.json) · [Checks](test_travel.py)

## 1 · Did anything happen on the trip?

The hand from 11 either waits or visits 16 and returns in two
writes. Another preparation compares a wait with the round trip
11 → 12 → 17 → 8 → 17 → 12 → 11 on writes 2 to 7. The vacancy
waits at 1. Closing loads match at the return. In both tests
the ring readings start to differ on write 3. After return,
the maximum absolute difference in the recorded ring rates is
0.3360 on the short test and 1.2424 on the long test. The
[paired](PAIRED.md) and [long](FAR_PHASE.md) phase readings resolve
the change in transport. The hands are first read at 5 and 15
at the last transfer, following the same final three writes.

## 2a · Keep the whole ambiguity of a cosine

Use $\pi/(6\ln3)$ as the reference interval per active origin write.
The slow rotation is $\pi/6$ radians per reference period. For
each detector setting, 12 full settlements bracket the threshold
in the supplied detector uniform to $2^{-12}$. Add $10^{-9}$ per
endpoint for numerical error. With the [calibrated projection](RATE.md),
opposed preparations cancel the arbitrary relative block phase,
leaving $c=5(P_0+P_2)-4$. The other port turns are full. Unknown
changes within the triplet would invalidate this clock.

Take all lifts $\pm6\arccos(c)/\pi+12n$ in period units. Subtract
the travel lifts from the waiting lifts, allowing both signs and
intersecting with the interval from minus to plus the window length.
There is no fitted initial angle. Each pair must have the same
initial phase, and time differences outside the excursion must
cancel. For a nonnegative deficit the full interval from zero to
the entire window is covered. Larger gains can alias on this clock.

| Window and detector | End write | Allowed absolute difference in nominal periods |
|---|---:|---:|
| Two writes, 5 and 15 separately | 9 | Below 0.0070 |
| Six writes, 5 | 10 | Below 0.0081 or within 0.0081 of four |
| Same excursion, 5 | 12 | Below 0.189 |
| Same difference at both endings | 10 and 12 | Below 0.0081 |

Bounds cover all three polarities separately. The two endings use
different suffixes. Intersect their intervals only for a common
early deficit. Independent tests lift in radians, propagate the
full five amplitudes, recover the scanned signs and check artificial
deficits, including one whole period. These are resolution bounds
for the controlled instrument. The [ordinary signs](MEETING.md)
do not provide that precision.

The [two-frequency theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean)
requires exact agreements at two incommensurable frequencies.
Here only the internal triplet angle has been isolated from the
transport phase. The [clock comparison](../../../../Lean/Time/ClockComparison.lean)
also requires physical identification of shared events. Neither
hypothesis follows just from the path labels.

## 2b · A prediction if this hand measures proper time

Assume that departure and reunion match between the two experiments,
the waiting observer at 11 measures $W$ wall periods, and each
leg has optical length at least $d$. Use light speed one, a
stationary optical geometry and lapse bounded above by $\kappa$
relative to the wall. Integrating $N\sqrt{1-v^2}$ and using
concavity gives $(\tau_i/\kappa)^2+d^2\le t_i^2$ on a leg lasting
$t_i$. The [two-leg implication](ReturnBound.lean) gives

$$
 (\tau/\kappa)^2+4d^2\le W^2 .
$$

No equal outward and inward times are required. At $\kappa=1$
a loss of at most $\epsilon$ requires
$d\le\sqrt{\epsilon(2W-\epsilon)}/2$. This gives 0.084 for
the short trip. The patches at 11 and 16 touch. The hand might
have stayed at their boundary. The long trip gives 0.156 and
the [entire patches](PATCH.md) at 11 and 8 are separated.

* With prompt visibility and arbitrary wall locations of the radar
  contacts the long trip would lose over 0.141 periods. Even using
  just $d\ge0.64$ requires $\kappa>1.022$ somewhere.
* For radar midpoints it would lose over 0.222 periods. Even the
  write-12 reading alone excludes that loss under unit lapse.
  With both endings the required maximum lapse exceeds 1.037.
* With unknown but common latency the midpoint floor still implies
  a loss over 0.162 periods. Unrestricted differences in detector
  delay remove this lower bound.

The [Lean statements](Station.lean) check the finite implications
from a duration bound and a separate ideal limit. For the exact
instrument law at twelve nominal turns both cosines are one. An
angle deficit in $[0,\pi]$ leaving this crest unchanged is zero.
The segment budget at unit lapse would then require $d=0$.
Finite detector brackets do not measure an exact crest.

On the [static Einstein branch](../belt/CLOCK_BOUND.md), nonnegative
mass and radial pressure, increasing areal coordinate and $2Gm/r<1$
give an outward nondecreasing lapse. The unit wall value would
bound it throughout. The [alternative interior](CAP.md) shows
what it costs to evade the bound. A different clock interpretation
or locating a measured signal instead of a load also changes the
question. No gravitational source has been inferred from these trips.
