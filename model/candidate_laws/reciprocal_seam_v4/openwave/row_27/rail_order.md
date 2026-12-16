# Which parent had to send first?

**2a · E sees the A pulse first. B sees the D pulse first.**
Each receives its more distant parent first on the supplied material
ruler. **2b · These two orders cannot both time a common flight law**
that preserves departure order and takes longer over a longer range.
No numerical conversion between the receivers' clocks enters this test.

[Replay](rail_order.py) · [Signed contrasts](rail_order.json) ·
[Checks](test_rail_order.py) · [Shared guide](../ELEVEN_HOMES.md)

## Two separate launches, two readings on each copy

Use Level 202, r3000, `20261203-electric-seams-v1`, seed 2026120202,
shot zero, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The [settled charges](../row_26/settled_bc.md) give A,J = 0,+1 and
D,L = −3,+1 in thirds. Use the [two-booking experiment](../row_26/return_work.md)
on those contacts. Hold all other stocks fixed. After free field write
one book AJ (+1) or DL (+4), after write two undo it, then continue
the field. Repeat without bookings on a matched blank. The launch is
the outward booking. The inverse is prearranged, without a reflected
signal. These are follow-ups on the registration. The archived DL
exchange alone does not implement this timing.

E reads its outward EF flux and B reads BK. Each compares on minus off
at matched stops on fresh copies. Neither receiver touches a source
seam. At launch both differences vanish. Here are the differences in
thirds at the first two subsequent field writes (absolute writes 2,3).

| Booking | EF first | EF second | BK first | BK second |
|---|---:|---:|---:|---:|
| AJ | 1/18 | 11/162 | 0 | 1/54 |
| DL | 0 | 2/27 | 4/9 | 40/81 |

This repeats the static branch comparison with actual return currents.
In the [signed survey convention](rail_match.md) an outward current δ
on seam s gives −δ Bₜ Uₙ₋₁ Bₛᵀ/9 at receiver t, n writes after booking.
Indeed the inverse removes the electric impulse, leaving the first
difference of the held step response. Each seam has both faces in
the [measured block](eleven_faces.json). The receipt converts predictions
within 10⁻¹² to small fractions and includes the next write as a check.
Threshold 1/108 in absolute value separates the displayed first hits
for errors below 1/108 per difference. These amplitudes assume calibrated
gain and a repeatable blank.

## An order test without synchronized clocks

Locate emission and detection at the parent homes A,D and E,B.
For A through E take positions (iu, (i mod 2)v), i = 1,…,5, with
u² = (1+1/√5)/2, v² = 1−u², on the proposed material ruler. We take this ruler as a hypothesis.
AE = 4u > DE = 1, and DB = 2u > AB = 1. Each ordering survives
independent range errors below (2u−1)/2 > .35.

Assume the two bins at each receiver really order first arrivals across
matched trials. Each launch has one departure common to both directions.
Allow arbitrary source-specific launch delays and arbitrary increasing
receiver clocks with fixed local processing. If A departs no earlier
than D, a later or simultaneous, longer trip to E cannot arrive first.
Thus E forces A before D. By the same reasoning B forces D before A.
This excludes even an unknown increasing flight law in a flat comoving
chart with any common monotone optical time. It only compares the order
required by such a reconstruction. A binned zero could instead reflect
cancellation, a late threshold or a direction-dependent response.

The contradiction also applies to these positions held at fixed proper
coordinates in the flat expanding chart with scale factor exp(κt).
For rate κ > 0, put z = exp(−κ Δt). A direct null trip from X to Y
satisfies |X−zY| = (1−z)c/κ. Assume all these homes are inside c/κ
from G. Flight time is departure-independent and the right side grows
strictly faster than the left as z falls. At B the squared distance
difference for D minus A is 16u²−1−12zu² > 0. At E the difference
for A minus D is (16u²−1)(2z−1). The D trip to E ends at z > 1/2
since 2|D−E/2| = √(9u²+v²) < |E| < c/κ. Both required inequalities hold.

## How far along each branch can the pulse start or end?

The static material ruler puts a point a fraction s along the branch
at parent i at (iu, p v + (2p−1)su, sv), with p = i mod 2. This is the
four-branch construction used by the material reconstruction team.
The same order argument works at **all four midpoints**. The prompt
paths AJ→EF and DL→BK span at least 4u and 2u along the guide axis.
For the delayed path AJ→BK let s,t be the fractions along AJ and BK
from their parents. Its squared length is

    u² + [v + u(s+t)]² + v²(s−t)².

This increases in each fraction since u > v. The same formula holds
for DL→EF. Even at both children the length is only
L = √3 (1+√5)u/2 < 4u. On AJ and BK require just
s,t ≤ (√3−v/u)/2 ≈ 0.557, so AJ→BK is at most 2u. DL and EF can use
any positions. Even equal ranges cannot put the later departure first.
At all four children, however, |LK| = 2u < |JK| = L, so the order
argument at K no longer works.

For **arbitrary placements** suppose each arrival time in one common
time unit is a launch offset plus an increasing travel time f(distance)
plus a fixed receiver delay. Adding the two strict arrival inequalities
cancels both launch offsets and both receiver delays. The bounds above
then require

    f(4u) + f(2u) < 2f(L).

This excludes constant speed and every increasing convex f. One
independent calibration could test the weaker requirement directly.
The average time per extra unit of range on [L,4u] must be less than
(L−2u)/(4u−L) ≈ 0.67017 times that on [2u,L]. The two orders alone
do not supply that calibration.

A shared face can give prompt electric response without timing the
ruler. Neither these writes nor a booking set a
duration on the material clock at G.

From the repository root run
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.rail_order`.
