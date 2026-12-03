# Level 202 closed-cut charge comparison

The two original closed contours give the same signed sum when the replayed
charge is inside. The sum follows its booked exit. A third contour surrounds
the outside stop so observers can compare the two separated regions on the
same preparation. All three contours avoid contact with either stop.
[Replay](native.py)

The replay uses the rank-10 birth at addresses 1597173463 and 1597173462. It
executes the strict write and the six booked full swaps using Reciprocal
Seam. Each seam comparison forms two separately oriented ideal phase
pointer records. The observer totals the outward readings after checking
that the two records agree with reversed signs. The archive supplies the
source and wiring. Preparation of the quiet neighbours and compensators,
the swaps, and the pointer comparisons are fresh simulated operations.
[Reciprocal Seam electric operations](../../../electric.py) ·
[Archived source and wiring](results.json)

| Preparation or control | Original six seams | Original seven seams | Outside six seams |
| --- | ---: | ---: | ---: |
| Before birth | 0 | 0 | 0 |
| Charged branch at inside stop | −1 | −1 | 0 |
| Charged branch at outside stop | 0 | 0 | −1 |
| Complementary neutral branch at either stop | 0 | 0 | 0 |
| Charged branch with seam coupling disconnected | 0 | 0 | 0 |
| Separately supplied half-flux reference | −½ | −½ | −½ |

The units are *e*. The blank gives three zeros. Adding one circulation
changes individual seam records while preserving the totals. A separate
check compares the local signed seam sums against the independent regional
port calibration after every coupled write and swap. [Port calibration](../regional_moments.py)

With equal bookings at the two stops, the paired records have means of −½
at each stop, second moments of ½, and cross moment zero. The paired half
reference gives the same means, second moments of ¼, and cross moment ¼.
The half reference is an independently supplied calibration of the ideal
meter. The dynamical claim covers one prepared source, the booked swaps, and
the emitted records on these contours. Excluding native splitting requires
a law-selected unit in a dynamical domain with meaningful alternatives.
[OpenWave criterion and review](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#8-rows-1-2-4-and-7)

From the RER checkout, run the replay and optionally reauthenticate the
geometry and source bytes against the archived tables.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.closed_cut.native
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.closed_cut.native --material /path/to/l202
```
