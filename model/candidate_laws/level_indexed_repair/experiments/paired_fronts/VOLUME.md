# The moving count in the regular extension

The [measured comparison](MOVING.md) is finite. We ask separately
whether making the same regular paid front indefinitely fine would
give the count clock of the spacetime paper. This is a calculation
on a continuation of the measured rule. There is no assumption
that larger spheres retain these fronts.

## A necessary change in the front

Write S and W for the final matched and averaged coordinates.
On one arm the observed hexagonal inequality is

    t ≥ max(|x|, |y|, |x+y|).

With s = t+x, w = t−x, u = x+2y it becomes

    s,w ≥ 0,    2|u| ≤ min(3s+w, s+3w).

For a displacement along the line, both final transverse coordinates
vanish. A flat Lorentz count with one constant weight per report
would have leading volume proportional to (SW)². This follows
from the two null axes and the fourth power of proper duration.

There is a direct obstruction. At any intermediate s, take both
arms to have the same w anywhere from 0 to W. On each choose
either sign of the transverse displacement with magnitude up to
min(s,S−s)/2. Both the outward and the remaining propagation are
allowed. This subset alone has volume

    W ∫ min(s,S−s)² ds = W S³ / 12    for 0 ≤ s ≤ S.

The ratio to (SW)² grows without bound with S/W. Changing the
constant positive arm weights cannot remove these reports because
both w readings were equal. Even densities bounded above and below
by fixed positive constants cannot restore the required scaling
over all such directions. This argument concerns the continuum
comparison variables. The lattice calculation below uses equal
weights.

More generally, suppose that two independent transverse widths at
fixed small W/S are each comparable to S times (W/S)^p. Assume
these are upper bounds throughout an interval and lower bounds on
a rectangle occupying a fixed fraction of its longitudinal extent,
with the transverse choices independent there. The volume then
scales as S³ W times (W/S)^(2p). Matching (SW)² requires p = 1/2.
With different exponents their sum must be one. This is a necessary
test on that class of comparisons. It does not impose a field
equation or prove that every repair must have a round first front.

## Count the actual lattice classes

For fixed s,u the least possible w before rounding is

    f(s,2|u|) = max(0, (2|u|−s)/3, 2|u|−3s).

Round it up to the first integer congruent to s−2u modulo four.
Call this m(s,u). Indeed x = (s−w)/2 and y = (u−x)/2 must both
be integers. All further choices differ by multiples of four.
For an intermediate transverse pair u,v let

    C(u) = m(s,u)+m(S−s,−u).

The slack 2W−C(u)−C(v) must be nonnegative and divisible by four.
Every four units may go before or after the intermediate report.
Distinct splits between the arms at that report are forgotten.
There are therefore one plus slack/4 different intermediate
averages when permitted. Sum over s,u,v. The two arm inequalities
bound 4|u| and 4|v| by min(S+6W,3S+2W).

| Scale | Rest (4,4) | Moving (8,2) | Boundary (8,0) |
| ---: | ---: | ---: | ---: |
| 1 | 269 | 146 | 19 |
| 2 | 3,833 | 3,031 | 85 |
| 4 | 60,861 | 56,209 | 489 |
| 8 | 972,565 | 973,205 | 3,281 |
| 16 | 15,563,045 | 16,209,197 | 23,969 |
| 32 | 249,076,501 | 264,642,685 | 183,105 |

Multiply both tip coordinates by the scale. Only the first line
was also counted directly from payments. At scale eight the two
timelike counts differ by less than one part in a thousand.
The near agreement does not persist.

## Compute the leading coefficient

Put G(x) = (f(s,x)+f(S−s,x))/2. At fixed s the length of the
allowed interval of intermediate averages is

    [W − G(2|u|) − G(2|v|)]₊.

Integrate over the whole u,v plane and over 0 ≤ s ≤ S for V. Rounding
the arm bounds changes each lattice column by a bounded amount.
There are O(n³) columns at scale n. The unrounded width is piecewise
linear on bounded support, so the Riemann sum also has O(n³)
error. The averages have spacing two. The count divided by n⁴
therefore tends to V/2.

Here is an exact evaluation. By symmetry use s ≤ S/2 and double.
The change x = 2|u| gives the ordinary length measure on x ≥ 0.
The cost G is zero on [0,s]. Push length forward by G. There
is an atom of weight s at zero. At each of the four corners
s, S−s, 4s and 4(S−s) in increasing order, the density changes
by the jump in the reciprocal slope. If the images of the corners
are pᵢ and the jumps cᵢ, those jumps are

| Range | Successive jumps |
| --- | --- |
| 0 < s < S/5 | 6, −4, −1/2, −1/2 |
| S/5 < s < S/2 | 6, −3, −3/2, −1/2 |

Integrate the positive part of W minus the sum of two costs using
these two copies of the measure. The section has volume

    s² W + s Σᵢ cᵢ (W−pᵢ)₊² + Σᵢⱼ cᵢ cⱼ (W−pᵢ−pⱼ)₊³ / 6.

Cut at the displayed ranges and each zero of a positive part.
The formula is cubic between cuts. [Exact rational integration](moving_limit.py)
gives V(4,4) = 123571/260 and V(8,2) = 185441/360. Their fourth-root
ratio, moving over rest, is 1.02032849. Reversing the longitudinal
motion gives V(2,8) = 23491/40 and a ratio of 1.05432517.
There is no common constant calibration of the fourth root on
this family. This excludes the chosen counting prescription for
these fronts. It leaves the [other detector](ROUTES.md), other
preparations and the repair law as a whole to their own tests.
