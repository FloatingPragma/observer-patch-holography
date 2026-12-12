# Which of two routes around the pentagon arrives first?

At face 444 two marked routes from face 38 meet **30° apart**. The shorter route on the smooth cone returns **two comparisons later** on the registered field. At a second pair the order agrees. Without the intermediate marks the first pulse and a delayed excess also differ in direction, by 30.75° at 444. The excess includes a contribution from the pentagon itself.

[Readings](readings.json) · [Apparatus](instrument.py) · [Independent forecast and controls](measure.py) · [Order proof](OpticalOrder.lean)

## One strength, two predictions

Use the [fully enrolled Level 4 chart](../README.md) of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The [earlier survey](../measurements.json) measured five turns about face 0 and the reciprocal magnetic ratio $6/5$. Under the [corner rule](../../../../SPEC.md) both identify the same missing sector. Six local sectors make one turn, so the developed cone has opening 300°. The polygon about 152 closes at 360°. These calibrations precede the new flights. They use the same fixed defect as the [charged release](../../../row_26/vacuum_release/cone/README.md).

On the cone, unfold the two routes into straight segments. Write $(x,y)$ for $x+y e^{i\pi/3}$ in local face spacings. A radial mark arrives at each endpoint after $r=6$ comparisons. The weaker of its two incoming side weights gives the offset $b/r$. Take $b=1,2$ on separate runs. The sender is $A=(r-b,b)$ and the two developments of the same receiver are $B_+=(-r,b)$ and $B_-=(-b,b-r)$. They differ by a 60° rotation. With $\theta=\arctan[\sqrt3 b/(2r-b)]$, the angular spans about the pole are $180°-2\theta$ and $120°+2\theta$. Both are below 180°, so both lifted segments miss the pole. All other lifts exceed the angular span of a straight segment avoiding the pole.

The bearings relative to the receiver's central pilot are $\theta$ and $\theta-30°$. The respective lengths are $2r-b$ and $\sqrt3 r$. For the conditional smooth model use constant stationary clocks and the [long-wave speed](../../../../SPEC.md) $c=1/\sqrt6$ face spacings per comparison. The two round trips then differ by $2\sqrt6(\sqrt3r-2r+b)$. This is a difference of geometric lengths. The unfolded static cone has no additional propagation delay or stationary redshift.

| Sender and receiver | Intermediate faces +, − | Simulated pulse bearings +, − | Recovered squared lengths | Smooth return difference − minus + | Recorded difference, hand radians |
|---|---|---|---|---:|---:|
| 38 to 444 | 1, 155 | +8.9483°, −21.0517° | 121, 108 | −2.9771 | 1.9852 to 2.0148 |
| 37 to 441 | 3, 153 | +19.1066°, −10.8934° | 100, 108 | +1.9219 | 3.9838 to 4.0134 |

## What the receivers measure

The two intermediate stations are at $(0,b)$ and $(r/2-b,b-r/2)$ in their developments. A station receives a positive electric circulation and its negative one comparison apart and immediately repeats the pair after confirming both magnetic signs. The destination returns the signal by the same station. Omitted-mark copies separate each reply from earlier signals. The incoming and returning directions at each intermediate station are opposite. The two arms use separate runs. This tests the proposed bearings with actual stations on both rays. It does not resolve two spontaneous images.

For an ordinary shortest leg of $n$ steps with $j$ in one local direction and $n-j$ in the adjacent direction, ordering the steps gives last-side fractions $j/n$ and $(n-j)/n$. Multiply the measured first angular moment by $n$. Its squared length is $n^2-j(n-j)$. The replay counts the weighted paths again on the whole graph and checks the measured side fractions and unique integer reconstruction. The plus legs use a single direction. The minus legs each arrive equally on two adjacent sides. Each minus leg takes six comparisons to traverse only $3\sqrt3$ face spacings. This directional dependence explains the reversal without a change in clock rate.

The sender's hand is on owners 37 and 39 at face 38, or 37 and 45 at face 37. Four verification waits add four comparisons to each return. The first sender records 26 and 28, the second 24 and 28. Regular continuations about 152 match both the bearings and the returns. Transporting the directions now puts the two endpoints at **different stations**, 214 and 122 from 637, or 213 and 131 from 635. Each cone-minus-regular hand interval contains zero and lies within ±0.016 radian. The cone identifies the two endpoints. Its local paths need no excess over their regular continuations.

## Remove both transponders

Launch the signed pair from the original sender alone. Align the regular plus continuation by the direct incident side and subtract its waveform. Before comparison 12 all samples agree within one division. At 444 the direct signal arrives at 11 and the first excess at 12. The hand on 793 and 795 records 0.9930 to 1.0079 radians between them. At 441, arrivals 10 and 12 are separated by 1.9929 to 2.0077 radians. The excess is a difference across two preparations. Its bearing relative to the first signal is −30.747° or −33.971°, respectively.

To verify what reaches the receiver, count negative-side shortest walks on the regular continuation. Each has six steps along each direction. After the first $r$ steps, let $j$ count the steps along the first axis. There are $\binom{r}{j}^2$ such walks. Their intermediate point is $(r-b-j,j-r+b)$. The added side of the cone has $j<r-b$, giving 887 and 662 walks. At equality the walk meets the apex. Each of the 36 or 225 apex walks gains $1/5$ over its regular contribution. The fraction arriving on the direct side is $j/r$ in each class. The [first unmatched walk identity](../optics/README.md) gives excess side weights $(437,457.2)$ and $(311,396)$ in units of $9^{-11}$. A second calculation on the complete sphere checks every shorter coefficient and both residuals. The separate regular minus receivers see all 924 walks at comparison 12, equally split across the two sides. No frequency taper enters this test.

## What the order rules out

If the two arrivals were earliest free rays in their respective lifts of a static rotationally symmetric optical metric, a smaller angular span could not arrive later. In a line element $a(R)^2dR^2+h(R)^2d\phi^2$, keep a path's radial history and multiply every angular displacement by the ratio of smaller to larger span, reversing its sense. This reaches the other lift with no greater length. Taking infima preserves the order. [Lean](OpticalOrder.lean) checks the finite compression inequality and its consequence on any monotone receiver clock. At 444 the larger span, 162.1034°, leads the smaller, 137.8966°, by one comparison. Identifying the two fronts with those earliest rays would require at least that much combined timing correction. A static radial lapse cannot repair the order alone. A relay constraint, interference or a different propagation regime can invalidate the identification.

The [hand calibration](../../charged_wave_ranging/clock_reader.py) supplies one radian per c3 comparison. Each interval uses 17 checkpoints, two binary settings and $2^{22}$ simulated copies per setting. Simultaneous 99% intervals cover count sampling with phase advances below the calibrated 2.5-radian aperture. The optical counters resolve simulated means to $10^{-13}$. The transponder trigger is $10^{-7}$, the more sensitive unrelayed test uses $10^{-12}$. At 444 the direct mark has only 956 counter units. The [c5 noise bound](../README.md#relation-to-the-released-packet-and-resolution) would need drive times square root of copies at least $8.72\times10^{12}$ for a sufficient rms bound of $10^{-12}$. No single-copy precision or physical proper-time identification is assumed. A gravitational interpretation still needs a material source of this geometry and a calibrated propagation and clock response on it.

## Replay

Use RER with the sibling Collider checkout.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_27/pentagon_light/geodesic
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.geodesic.measure --verify
python -B -m pytest -q "$d"
src="$PWD/$d/OpticalOrder.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$src")
~~~
