# Can a change of clock rate explain the return?

[Fold](../README.md) · [Plan](SOURCE_PLAN.md) · [Service](source.py) · [Local calibration](calibration.json) · [Echo](source.json) · [Checks](test_source.py)

**2a · Observer measurements.** Two preparations at C give the same reduced response at A for every input direction. One is equivalent to a random phase about Z in the corrected channel. The other changes the conditional Z reading of an initially equatorial signal. A timing change alone under the same Z generator cannot explain the latter. This test distinguishes two local mechanisms at the instrument. A gravitational source, a proper clock and the final law remain open.

## A source made by Fold

Use A, B and C as in the [round trip](ECHO.md). The only initial tips are X. On (6,3), join B to C and release the old sender on a physical direction $d=(a,b,c)$. The two reported signs $s_0,h_0$ leave C with
$$ (u,v,w)=h_0(a,-s_0 b,s_0 c). $$
This follows from the [relay](../relay.py) and independently from the full comparison table. No nominal direction is written directly into the retained tip. The question direction is supplied.

On independent bookings C reads its retained tip along X, Y or Z. Multiply that outcome by the corresponding component of $(h_0,-h_0s_0,h_0s_0)$. These three means calibrate $a,b,c$. On fresh trials leave the tip unread. Send another X from A through B to the waiting C, back to a fresh B and home to A. Each handoff uses a ZZ join and an X release. The other receivers start at X.

## The exact transfer

Let $s_j,h_j$ be the two signs at handoff $j$. For any incident direction $(x,y,z)$ at A, multiply the terminal X, Y or Z result by the corresponding component of $(H,HS,S)$ with $H=\prod_j h_j$ and $S=\prod_j s_j$. Write $q=s_1s_2$. Conditional on the preparation at C,
$$
 p(q)=(1+qwz)/2,\qquad
 m_q=\frac{(ux-qvy,\ uy+qvx,\ z+qw)}{1+qwz}.
$$
Condition only on positive branches. Indeed, the first relay changes signs of the three components by $(h_1,h_1s_1,s_1)$. The join with C multiplies the complex transverse components and adds the longitudinal components with normalization $1+qwz$. Its release and the return through fresh X poles contribute only the remaining chart signs. The [full two-tip calculation](test_source.py) tests the local formula without using this reduction, including a zero-weight branch.

Averaging over $q$ yields $(ux,uy,z)$. Weighting by $q$ first gives $(-vy,vx,w)$. The first two preparations use $(3,4,0)/5$ and $(3,0,4)/5$. They agree exactly after the average, even if the opening signs are kept. For $w=0$ the two conditional transverse actions are rotations by opposite angles and Z stays fixed. For an equatorial input and nonzero $w$ the terminal Z mean on branch $q$ is $qw$. No change of the rotation angle about Z produces it, even with arbitrary timing noise correlated with $q$, if the input, axis and detector calibration are retained. The test allows changes of the generator, preparation or apparatus as alternatives.

## A reserved prediction

**2b · Shared events.** Apply the three opening corrections also to the returned components. Keep the ordinary X reading and weight each of Y and Z by $q$. Their means must reproduce the three local readings of C. The reader receives only the axis index and the signed reports. Every home receives the same corrected data. Physical question settings remain visible to the controller.

Each displayed triple is three means of 512 signed answers on separate trials. The two right columns reuse the same echoes. The [plan](SOURCE_PLAN.md) includes an X control.

| Homes | Preparation | Local at C | Ordinary echo | Echo with the parity comparison |
|---:|---|---|---|---|
| 20 | XY | 0.621, 0.781, −0.047 | 0.543, 0.082, 0.012 | 0.543, 0.813, 0.031 |
| 20 | XZ | 0.641, −0.051, 0.727 | 0.613, −0.039, −0.051 | 0.613, −0.086, 0.777 |
| 80 | XY | 0.621, 0.762, −0.020 | 0.652, 0.031, 0 | 0.652, 0.813, 0.063 |
| 80 | XZ | 0.582, −0.039, 0.813 | 0.609, −0.051, −0.008 | 0.609, 0.020, 0.785 |

All 48 means meet the simultaneous bound $\sqrt{2\log(9600)/512}$, below 0.190. All recovered readings agree with local readings within twice that bound. Both XZ experiments put the weighted Z mean above 0.58 at that resolution. The XY readings remain compatible with zero. A home can recover a sign of the intervening preparation that was absent from the ordinary marginal. Inferring energy or gravitational redshift would require a further physical identification.

## Replay

The local records were frozen before the echoes. Counts are ordered by question preparation, terminal axis, parity sign and corrected answer, minus first. Local counts use positive parity by convention. Ordered binary SHA-256 digests of the packed deliveries are hashed in groups of 64, then the group digests are hashed in seed order. The first release per group runs in both service orders. These are native Python Fold releases.

~~~sh
python -m model.candidate_laws.fold.transfer.source --local --workers 4
python -m model.candidate_laws.fold.transfer.source --workers 4
python -m pytest -q model/candidate_laws/fold/transfer/test_source.py
~~~
