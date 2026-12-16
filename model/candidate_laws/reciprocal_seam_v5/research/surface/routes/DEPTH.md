# How much depth can two surface marks carry?

Two surface reports can label a volume. In this survey
**one charged endpoint leaves at most 588 distinguishable
positions** in the specified role. A joint electric
comparison and two center readings distinguish all
11,778 bookings. Interpreting the two marks as a
compact charged body imposes a separate restriction.
On the stated refinement a body of bounded extent
in contact steps loses the depth coordinate.

[Protocol](WORK_PLAN.md) · [Calculation](paired.py) ·
[Tests](test_routes.py) · [Position calibration](README.md)

## Registered pairs

Use the earlier Level 202 radius 3000 cut of
`20261203-electric-seams-v1`, seed 2026120202.
The manifest SHA-256 is
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Use the [signed bookings](../../../../reciprocal_seam_v4/openwave/row_26/screen_inputs.py)
with extract SHA-256
`651ddcd147f57e932978505d7e04bb4263a8e124f43615843d2daaa120d00b6c`
and [induced patch](../../../../reciprocal_seam_v4/openwave/row_26/screen_patch.py)
with SHA-256
`def93614e715b4bc52d650cb08574656d5fd5328b3d96f9f54c91641f637cf2e`.
Observer 0 at 1597151118 uses the C frame.
Home 1597151106 uses the deposited signed routes.
The [earlier optical construction](../../../../reciprocal_seam_v4/openwave/row_26/paired_screen.md)
compares their positions. We use its registered
pairings and check the [integer lattice](../../../../reciprocal_seam_v4/openwave/row_26/screen_area.py).
The choice of two reports for one placement, their
orientation and the relative axis scales remain
inputs. The electric experiment is a new apparatus
using v5 operations on this calibration.

For a signed leg (u,v,w) from the second home put
x = −w and y = u−v. From C these are n₀−1 and
n₂−n₁. Each leg obeys u+v+w = 1. Both terminals
have the same x. Order their readings p < q.
The unshifted paired coordinates are

    X = x,   Y = (p+q)/2,   Z = (q−p)/2.

The 29 longitudinal sections together give 1,046
different (X,Y) centers. Depth Z runs from 8 to 56.
The measured signs and the independent C calculation
give identical coordinates after the same origin
subtraction. The paired ruler uses axis lengths
(√3,1,1)/2 in the registered comparison unit.

## Which electric reading needs both marks?

On a new copy send a lower to the smaller-y terminal
and treat the other terminal as a neutral mark.
Only the lower changes the electric work contrast
of the [signed deliveries](PULSE.md#work-and-its-return).
Even an arbitrary function of that lower endpoint
has just 588 distinct inputs. Changing the other
endpoint can change depth while preserving the
entire lower reading. Exchanging the assignment
leaves 589 distinct inputs in the other role.
A neutral timing reading or a second trip with a
charged probe supplies extra information.

Try to reproduce the response D = Y²−Z² = pq in
raw chart units. It is a traceless quadratic in
the two equally scaled directions. A single
additive price f(first) + g(second) could use
arbitrary local nonlinearities, gain corrections
and offsets. Its alternating sum on a rectangle
must still vanish. The following four bookings
all have X = 2.

| Booking | First terminal | Second terminal | p | q | D |
|---:|---:|---:|---:|---:|---:|
| 21852 | 1597166750 | 1597172126 | −53 | 11 | −583 |
| 21660 | 1597166750 | 1597170254 | −53 | 59 | −3127 |
| 20559 | 1597171832 | 1597172126 | −9 | 11 | −99 |
| 21609 | 1597171832 | 1597170254 | −9 | 59 | −531 |

The contrast is 2,112. The largest absolute error
must be at least **528**. This retrospective bound
is exact on the full registration. Assign a potential
V to every terminal. For an ordered pair a,b require
V(b)−V(a) ≤ D+528 and V(a)−V(b) ≤ −D+528. Starting
at zero, lower each potential by the tighter incoming
bounds until stationary. The calculation verifies the
resulting integers on every booking. Taking f = −V
and g = V attains the bound. The two roles are
disjoint here.

More generally, on this chart every quadratic has
an additive part and at most one independent mixed
term pq. Indeed X is available at either end, Y,Z
are linear combinations of p,q, YZ = (q²−p²)/4
and Y²+Z² = (p²+q²)/2. The rectangle proves the
mixed term is necessary in this class. Sending
both records to a calculator also permits ordinary
multiplication. The bound concerns a *sum of
independent local prices*. It does not constrain
joint processing or an intervening field.

## A reversible electric comparison

At a comparison home use an extra line of 4M sites,
M = 62. Put M lowers at each end, 2M vacancies in
the middle and zero internal field. Supply the
exterior and the stock reservoirs. Use three fresh
banks with requests t equal to p+q, p and q. The
first bank accepts the combined signed tally. This
is a controlled operation on classical reports.
No mark at a terminal spontaneously writes the
other terminal's field.

For positive t transfer t lowers from the left to
the first t sites right of the central cut. At each
stage shift the already delivered block one site
right, starting at its rightmost member. Bring the
nearest unused lower through the vacancies. For
negative t reflect the whole protocol. On each
active link repeat a registered sharp primary offer
until the lower moves. A failure has probability
one half and changes neither stock nor price.
Keep every comparison. The exact work follows
by conditioning on the next success, which occurs
almost surely. Reverse all successful transfers
in reverse order, using fresh attempts. All
material and fields return. The measurement history
remains.

For k = |t| the outward leg uses k(M+k) successes.
At the stop the central link reads 3t. Its work is
t²/2. Across the whole line, M+1 links carry
magnitude 3k and two ramps have magnitudes 3j
for 1 ≤ j < k. At k = 0 all are zero. The full
field work is therefore

    H(t) = [(M+1)k² + 2 Σ(j², 1 ≤ j < k)] / 2.

All outward field increments are positive and the
return gives them back. The program checks every
step with the actual write columns, checks both
price formulas independently for all 125 possible
settings and verifies reversal. Across the three
banks the largest total outward field cost is
316,468 and the largest number of outward successes
is 13,904. At 64 attempts per success the probability
of any timeout on all three round trips of one
booking is at most 27,808 times 2⁻⁶⁴. The external
preparations and memory reset are unpriced.

The combined **central** price minus both individual
central prices is pq. From the shared center reports
and this price the reader infers Z² = Y²−pq. The
positive ordering fixes Z. The 114 distinct requested
settings suffice for all 11,778 placements. The
whole apparatus price gives a different response.
This test realizes the mixed measurement in a
controller. It provides no intrinsic rest price,
binding force or autonomous bulk dynamics.

## What survives refinement?

Suppose the two marks are the actual constituents
of one localized body. With common w, the signed
leg differences are Z and −Z on the other two
axes. Every enrolled step changes just one signed
count by a unit. Thus any connecting route inside
the chart has length d ≥ 2Z. Test this on every
booking by shortest paths in the induced contact
cut. The distances range from 18 to 124. All are
strictly longer than this lower bound, by 2 to 22
contacts. An independent bidirectional search checks
examples at both extremes and the largest depth.

| First | Second | Z | Minimum contacts in the cut |
|---:|---:|---:|---:|
| 1597171731 | 1597171979 | 22 | 46 |
| 1597150274 | 1597152369 | 21 | 64 |
| 1597155425 | 1597149569 | 56 | 124 |

This cut restricts available paths. Its detours
need not persist outside it. The signed inequality
holds wherever the chart and its step rule hold.

Consider a family of such readings with depth unit
h tending to zero. If the measured terminal distance
d remains tight in contact counts, then for every
fixed positive depth z

    Pr(hZ ≥ z) ≤ Pr(d ≥ 2z/h) → 0.

A stronger work test applies if the two signs are
a transported lower and its compensating deficit,
with unchanged exterior, no other moving charges
and electric changes three times integer currents.
Let B and F be initial and final electric work. By
the [integer flow bound](../formation/MOTION.md#a-bound-for-the-actual-readout),
18(B+F) ≥ 5d ≥ 10Z. On blank links F ≥ d/2 ≥ Z.
Indeed sum absolute current against the unit
Lipschitz distance from the source. It must carry
at least d unit steps. Each such unit costs at
least five in the sum of the two squared electric
readings. Averaging the outcome inequality gives

    Pr(hZ ≥ z) ≤ 9h E[B+F] / (5z).

Bounded mean work in those fixed units therefore
also collapses the depth. The actual lower plus
neutral marker does not itself meet this second
charge hypothesis.

These are restrictions on a particular identification
of the body with its two terminal marks. A detector
pair can remain widely separated while reporting
one localized event. Such a code would need its
own evidence that nearby reconstructed events
propagate into each other, that a localized
excitation persists, and that multiple observers
can track its identity and energy as resolution
changes. A different work calibration or a long
range preparation also requires a fresh test.
