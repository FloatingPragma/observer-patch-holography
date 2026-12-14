# How do the work, reference and arrival readings compare?

## Prepare one lower

A starts at the home of the first cable and compares
active and parked paths. Put U = exp(−iM) for the
[ordinary release](CABLE.md) above the store. A keeps
the sum port (I+U)/2 for 72 comparisons. Delay controls
allow all branches the same elapsed exposure, with each
inactive count spent parked. Each first difference port
is a refusal. The [preparation](visit.py) retains its
probability and unnormalised work. These and the accepted
branch account for the entire input since both ports
commute with M and their effects sum to identity.

At f = 0 and −1 the yields are .511124 and .507108.
Each price λ acquires amplitude modulus |cos(λ/2)| per
round. The ratio of the two weights from a home launch
is bounded by the initial amplitude ratio times the
72nd power of the ratio of these moduli. The unwanted
amplitude after normalization is below 10⁻¹⁰ in both
cases. The same calculation gives the preparation of a
neutral upper with zero minimum.

On fresh copies A measures the negative swap probability
a and tip probability b. The work above storage in the
first exposure is 2ga+db. Neutral one-link arrivals
at 1, 63 and 1023 counts fix g. A separate colour
[calibration](../opposed_tips/prediction.py) fixes the
electric unit through a sum-port comparison on a colour
and a vacancy. The first rising branch of each instrument
and its later resolved windings are calibration assumptions.

C interferes a split charge with the parked stock. The
second sign is filled. In the withdrawal comparison C takes
the tested column out of that filling and coherently puts
it back or parks it. The orthogonal column remains occupied.
For amplitude z on the tested path, two sum-port probabilities
are |z+1|²/4 and |z−i|²/4 plus the common contribution
of the other occupied column. For a sharp line this
contribution vanishes. The replay includes it and checks
the norm error. The two clocks read opposite frequencies.
At f = 0 withdrawal gives .040562199 to .040562202 and
at −1 it gives .013766092 to .013766095. A common shift
of the active pair against the store changes these two
prices in opposite directions and evades a pair-only test.

## One moving visit

Use a periodic row of three receivers. Give the lower both
signs and both physical cable positions. On one sign the
relative contact acts by U and on the other by U†. Next
mix the signs by one neutral comparison V. Route the
two results by one holder in opposite directions. Undo
the comparison using three more neutral comparisons,
since V⁴ = I. Each transfer carries the orbital position
as well. The [bookings](visit.py) use these operations in
that order.

During each neutral mix the position and sign are coherently
decoded into equal-price storage and a neutral word. On two
empty or two occupied seats use the corresponding even or
odd neutral flag. This requires coherent control of whole
transfers, preserving the total number and returning the
auxiliary records. Movement of material and its reciprocal
copies is booked between the free intervals. A free interval
cannot silently drop unequal electric prices. The equal-price
routing and neutral comparison are resources of the proposed
apparatus. The calculations do not simulate its entire
fabrication, scheduling or controller cost.

A visit has one charged and four neutral exposures. An
electric impulse test adds a field hold, with a matching
idle hold on the reference run. Observers compare completed
visits in the same booking. These durations are distinct
from counts of the physical swaps needed to route stocks.
No conversion from a visit to a universal time is used.

The [signed chart preparation](../chart_links/CHARTS.md)
carries a spatial pair on sixty slots. Resolve the sign h
of i times a left half turn coherently. Reverse the routing
sense when h reverses. A [slot replay](spin.py) uses the
same charged launch on both senses. It agrees with direct
holder shifts on all three axes for one through four visits.
After one visit each neighbour has probability 1/2 of the
extra stock. Projecting on its first sign and low column
gives 1/4 there. The full turn gives −1. The transverse
means on the two signs are (−.809017, −.309017) and
(.809017, .309017). Two aligned arrivals at the controlled
fork give difference probability one, versus zero on the
idle control. The ordinary bare contact is blind to this
spatial address. Its price alone does not select a spin.

## Read the moving line

On a low column, take h = 1 and phase increment p. In the
two-sign basis the visit is

    W = [ cos p   sin p ] diag(exp(−im), exp(im)).
        [−sin p   cos p ]

This follows by conjugating the two directed translations
by the actual neutral V. The determinant is one and half
the trace is cos p cos m. Write its eigenvalues as exp(±iE)
with 0 ≤ E ≤ π. The characteristic equation gives

    Wᵗ = cos(tE) I + sin(tE)(W−cos(E)I)/sin E.

At p = 2π/3 compare first-sign occupations with all second
seats full and on a second bank with the extra first-sign
column. The difference is
1−sin²(p) sin²(tE)/sin²(E). The [arrival reader](frequency.py)
uses visits 0, 1, 2 and triples centred at 4 through 4¹² in
powers of four. For samples P₀,P₁,P₂ the ratio

    (P₀−P₂)/(2(P₀−P₁)) − 1

gives z = cos(2E). Put ω = π−E on this branch. For the
triple a,b,c about t the direction of
(2b−a−c, (a−c) tan ω) gives 2tω. At each step enclose
the component intervals in a disk and require a unique
winding. Then m = acos(2 cos ω). The low branch follows
from the constant trial vector's bound m ≤ d/2.

From these arrivals alone the reader [predicts](frequency.py)
both sign occupations, loaded and unladen, at all three
holders for localized launches at visits 2, 9, 37 and 127.
The predictor uses the travelling basis with a rotation by
m. The [site replay](sites.py) instead uses the original
two-position cable maps and the neutral comparison.
Each visit has operator error bounded by the half width
of m. The sum over visits bounds the change in occupation
by propagating the unit detector backwards to the initial
occupied projector. Add 10⁻⁷ for preparation and rounding.
Across both fields the largest deviation from a central
prediction in 96 simulated frequencies is .001138.

## Independent pressure test and counting errors

An extra hold uses two terminal fields starting at −1 and
−2. Their differences are ±1/36 above the unused bills.
The plate therefore acts like p = 1/36 on a uniform lower.
C calibrates the actual phase against the idle path.
The [impulse test](clocks.py) resolves E using the same
triples at 16 times the waits. Here 16E is in (0,π/2)
by E ≤ m+p. The [timing comparison](ORDER.md) includes
the rejected continuous prediction.

Each rate uses independent simulated binomial draws. For
N trials and K rates per family the Hoeffding allowance
is √(log(2K/.01)/(2N)). The occupied differences use
twice the allowance. The clock quadratures use the disk
of their rectangle, beginning in [−π/2,π/2]. The neutral
gain and price probes use binomial tail inversions at
.01/(2K) per side.

| Family | Rates | Trials per rate | Seed |
| --- | ---: | ---: | ---: |
| Moving arrivals | 156 | 4000000 | 827 |
| Work, clocks and field impulse | 243 | 4000000 | 839 |
| Independent colour | 3 | 2000000 | 821 |
| Local arrivals | 96 | 2000000 | 853 |
| Seven-visit impulse | 156 | 4000000 | 857 |

Each family has simultaneous coverage at least 99% under
the declared sampling model, giving at least 95% across
all five. The arrival differences include 5 × 10⁻⁶ for
numerics. The clock rates include 10⁻⁷ and the long
impulse differences add 10⁻⁵. A [55-digit check](bounds.py)
evaluates the two-component sine quotient independently.
The largest discrepancy at the long waits is below 10⁻⁶.
These counts assume phase stability over the declared
waits. They do not measure drift in a physical apparatus.
