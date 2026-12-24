# A comparison on one clock

**The two [focused interiors](RADAR.md) disagree on a deadline.**
A sender would use two marks, each with a calibrated round trip
of 90 active writes. The question is whether the first signal
relayed from one mark to the other and back to the sender can
return by write 97 after launch. All timing uses that sender's
clock. The marks, prompt relays, null propagation and radial
calibration are proposed apparatus. The archive contains no
identified reading of this experiment.

[Interval bounds and trigger check](relay.py) · [Results](relay.json)
· [Independent checks](test_relay.py)

## 1 · What is available in the records?

The [original L3 deliveries](../outside_survey/REPLAY.md) give
corners 105 and 260 joined by a side. On the supplied round
chart their directions differ by 0.1610527854 radians. The
choice followed a search for a resolvable comparison over
adjacent marks, radii and integer deadlines. Their use as
bearings at radar radius 45 is an assumption. A corner index
alone cannot locate a mirror.

Use the first integer relay label at or after the midpoint of
the last window. The constructed profiles remain fixed beyond
that midpoint. The radial legs take 45 writes each. Compare
arrivals before or at the deadline, allowing no handling time.

| History | Earliest send | Deadline | Active stop | Shrinking model, upper time for the middle leg | Growing model, necessary time if within seven |
|---|---:|---:|---:|---:|---:|
| L3-1804 | 146 | 243 | 316 | 6.940 | 7.070 |
| L3-2804 | 44 | 141 | 112 | 6.739 | below 7 |
| L3-3804 | 117 | 214 | 259 | 6.897 | 7.049 |
| L3-41004 | 124 | 221 | 272 | 6.835 | 7.017 |

Bounds are rounded outwards. L3-2804 runs out of active
records and this comparison is inconclusive there. L3-3804
and L3-41004 have [failed sky forecasts](SKY.md). The
distinction concerns these example metrics. L3-1804 has
the strongest case for testing the comparison.

## 2a · Can the hands perform it already?

Check every possible start in this window. The number of
pairs of hand readings exactly 97 writes apart is 95, 0,
55 and 83 respectively across all homes. The two comparison
homes 0 and 1279 have zero such pairs on each history.
The [reader](relay.py) verifies the sign mask independently
from the transaction words. The two homes can count the
other homes' active records after delivery.

A pair of readings would only supply two occasions. Under
[Spindle](../law.py) the [reset](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/law.py)
prepares the same hand for both answers. The measured sign
enters the journal. The [field step](../../unison_loom/law.py)
uses the transaction gain independently of that answer. An
isolated reset sign cannot act as a message that modulates
the later electric response through that step. A tagged
transfer, an independent delay calibration and a measured
return would be needed for this protocol. The absence of a
hand pair is no test of either volume trend.

## 2b · Why a curved shortcut cannot erase the difference

Write $\theta$ for the separation, $r_*=45$ and $p_j(r/L)$
as in [the construction](RADAR.md). At the last cut of the
shrinking example $A=d/2$. A path at $r_*$ along a short
great-circle arc takes at most
$\theta [r_*-Ld p_a(r_*/L)/2]$. This is an upper bound on
the earliest arrival.

Suppose a causal path in the growing example arrives within
seven. Its maximum radial excursion $x$ is at most 3.5 since
it must come back. The function $r-Ld p_a(r/L)/4$ is
1-Lipschitz here. Indeed $p_a'(u)\le a$ for $a\ge2$, and
$da/4\le2$. Hence $S\ge C-x$ all along the path with

$$
 C=r_*-Ld p_a(r_*/L)/4-Lp_b(48.5/L).
$$

The total radial variation is at least $2x$, the angular
distance at least $\theta$. The triangle inequality for
the two length components gives a required time at least

$$
 \sqrt{4x^2+\theta^2(C-x)^2}\ \ge\
 C\theta/\sqrt{1+\theta^2/4}.
$$

If the right side exceeds seven the assumed path cannot
exist. This is a test against all paths, including excursions
near the thin layer. The interval arithmetic allows changes
of 0.001 in $L$, 0.00001 in $d$ and $10^{-8}$ radians in the
chosen angular separation. These are arithmetic allowances
on the model parameters. They give no physical measurement
uncertainty. Unidentified delays could erase the distinction.

The [output](relay.json) also gives a one-write comparison
with much finer angular marks, chosen separately for each
model pair. It uses $x\le1/2$ and the minimum transverse
ruler over the corresponding radial interval. Those marks
would require finer angular calibration than the adjacent
directions used above.
