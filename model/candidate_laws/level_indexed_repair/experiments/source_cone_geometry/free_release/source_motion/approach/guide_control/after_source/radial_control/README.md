# One previous payment reverses the apparent source deflection

On the original guide the occupied source made a probe turn away from C relative to a vacant-source release. At either fork, let Y perform **one paid job before the release**, collecting its output before it can travel. The same source now gives a difference **toward C** in the component perpendicular to the entering path. This holds at both ranges and for every positive assignment of the probe flight times. The full measured change still misses the radial direction by at least **49°** at the nearer fork and **66°** at the farther one. [Advance forecast](PLAN.md) · [Native comparisons](books96.json.gz) · [Double-dose survey](books192.json.gz)

## What the observers recorded

C’s drive and return, its source bid and the probe’s route to Y reproduce the [original experiment](../README.md). At the fork the previous sender is P. F is the old exit on the vacant preparation and O is the third neighbour. Each cell shows the actual next recipient. All driving and service inputs stop before the probe is released.

| Earlier funded jobs at Y | 0 | 1 | 2 |
|---|---|---|---|
| Eight-contact guide, vacant C | F | P | O |
| Eight-contact guide, occupied C | P | O | F |
| Two-contact bypass, either source | F | P | O |

Both forks, both collar widths and the held ruler dose reproduce the forecast. Each additional job has its own matching signed receipt and issue. On the long guide an astronomer who knows the job count can infer C's occupancy from one exit. If an apparatus assigns equal weight to these three preparations and discards the job history, its exit distribution is exactly uniform on either source holding. A single late exit then carries no information about C occupancy. The laboratory sets these weights.

## Does the response point toward the source?

At each detection, disposable copies buy distances from C, P, Y, F and O, using 96 or 192 grants per buyer and a matched zero purchase. Take the incoming line at Y as the common longitudinal direction. In each arm choose the positive transverse axis toward C. A return to P has zero transverse displacement for every choice of elapsed time. The other exit has the indicated signed displacement. At zero earlier jobs the sign is negative because the non-backtracking arm is the vacant one; at one earlier job it is positive because the non-backtracking arm is the occupied one.

| Fork | No previous job, occupied minus vacant (96) | One previous job, occupied minus vacant (96) | One job, held 192 |
|---|---:|---:|---:|
| Near, …788051 | −0.164565 | +0.457617 | +0.454452 |
| Far, …788058 | −0.354004 | +0.218601 | +0.220482 to +0.220947 |

These values are displacements in the measured work ruler. The corresponding three-position acceleration component multiplies the nonzero displacement by **2/[v(u+v)]**, where *u* and *v* are its incoming and outgoing leg intervals. The bypass gives the same exit and work distances on both source holdings in every phase. On the long guide the two holdings' distances agree exactly at zero jobs. One or two jobs give slightly different distances across holdings. Choosing either holding’s measured local axes preserves both sign conclusions, and so does allowing independent ±1% errors in each of the six distances of each local tetrahedron. That is a tolerance test, independent of the unknown physical accuracy of the ruler.

On the one-job phase, the vacant probe returns to P, so its entire three-position acceleration lies along PY. The occupied arm’s contrast therefore lies in the plane PYO once the two incoming lines are identified. Six distances on the occupied arm place C **0.75944** work lengths off that plane near and **1.00428** far at 96 grants. On the measured tetrahedron this puts the source direction at least 49.77° and 66.57° from every possible contrast vector. The corresponding lower bounds at 192 grants are 50.01° and 66.62°–66.63°. The independent one-percent tolerance preserves a strictly positive plane offset. These statements use each individual tetrahedron's stationary Euclidean interpretation. They rule out equating this finite routed response to an acceleration directed at C on that ruler. Free fall in a physical spacetime and an ordinary gravitating mass at C require further premises.

## Time the probe that actually made the turn

Four motor sites sent a payment through each of their three doors for 19 turns on each one-job preparation. The two alternate exits F each paid their own Y and the other path’s O. The other two motor sites paid the entering P on each path. All timing payments were retired on arrival. The near P motor ran at site 25, also the B source-control site. The acquisition restores the original holdings after timing, and checks that the full probe took the same route as on the uninstrumented preparation. The mounted experiment has its own history and the spatial survey is the one already taken on the original one-job probe. [Timed protocol](CLOCK.md) · [Complete timed books](clocked.json.gz)

| Actual event on the occupied source | Near observer’s local mark count | Far observer’s local mark count |
|---|---:|---:|
| P issues to Y | 8 | 4 |
| Y receives from P | 7 | 4 |
| Y issues to O | 8 | 5 |
| O receives from Y | 8 | 5 |

Each Y receives one of its own clock payments between receiving and issuing the science payment. The columns compare events at three stations. Subtracting raw counts from different stations would require a clock graduation and phase correspondence.

For the three-position reading, date P’s issue, Y’s receipt and O’s receipt. Let *T = v(u+v)* using those three events. If an astronomer keeps only the positive transverse component, forcing **one inverse-square strength** on the two one-job readings would require **T near / T far = 1.763931** at 96 grants or **1.730930 and 1.727497** on the two held collars. There is no fitted strength in this test. For radial acceleration toward C, the expected transverse component is proportional to *H/r³*, where *r* is CY and *H* is the altitude of C above PY. The measured value is *2h/T*, where *h* is the surveyed transverse displacement. The ratio of the two measured values of *h r³/H* gives the stated requirement.

**What the new clocks decide.** Every strictly positive ratio is compatible with the complete signed timing observations. Even granting all six reporting stations exactly uniform clocks, this ambiguity survives with their numerical phases held fixed across the two competing accounts, both paths and all controls. For an explicit witness, assign integer mark dates at both P and both O, offset near Y by 3/4 period and far Y by 1/1024. Fix **both P-to-O durations to exactly 3/4 period** in all compared accounts. Give *v* the common strict value 3071/4096 in both runs. Two limiting accounts on the same clock readings take the near/far pairs of *v* to (0, 3/4) and (3/4, 0). The [exact reader](clock_read.py) extends all three accounts to dates for every payment, using non-strict order only at the limits. Convex mixtures with the strict account give every finite positive near/far ratio, including one and each required geometric value. These dates are possible assignments on the observer records. A held clock measurement determining the location of Y arrival and O detection *within* their bins would constrain the scalar comparison. The out-of-plane test already rejects the full radial vector on this apparatus.

Run `python -IBS read.py` and `python -IBS clock_read.py` to check the geometry and time bounds. In the simulator environment run `python -IB acquire.py`, `python -IB acquire.py --held` and `python -IB clocked.py` to reproduce the records.

Moving the assumed centre gives a stricter [three-phase direction test](central_direction/README.md). The [two-job probe clocks](two_job_clocks/README.md) identify a single fractional reading at the near fork that would exclude the remaining inward-projection account on the held ruler.

The two fork observers also made [clocked round trips to both possible landings](radar_comparison/README.md). The mirrors record different local turnaround intervals; the measurements constrain how the paid work ruler can be identified with a physical propagation range.
