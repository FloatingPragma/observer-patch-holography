# Which timing changes preserve the rest line?

## A resolved error

For [one visit](MOTION.md), cos E = cos m cos p. The
neutral line has right slope one at the origin. The
charged line has E′(0) = 0 and E″(0) = cot m. Its
inverse curvature tan m exceeds m at both biases. This
is a statement about the variable-pitch continuation.
A separate finite impulse measures a difference directly.

| f | Measured angle at p = 1/36 | From the visit | From √(m²+p²) |
| ---: | ---: | ---: | ---: |
| 0 | .04915764242 to .04915764254 | .049157640 to .049157644 | .049161944 to .049161949 |
| −1 | .03100099237 to .03100099247 | .031000990 to .031000994 | .031001776 to .031001780 |

The predictions use the separate addition clock and
calibrated field impulse. The moving angle is a phase per
completed sequence. The work of activating the charged
comparison at rest does not establish a conserved energy
for a changing schedule.

## A class of alternatives

In each slot choose s = ±1 for the charged comparison,
interchanging the two cables before and after the visit
for −1. Choose v = −1, 0 or 1 for the sense of the shift,
including staying put. Keep the matched neutral comparisons.
A word has positive signed sums L = Σs and V = Σv after
choosing orientations. Its zero-pitch phase starts at Lm
on the unwrapped branch and its neutral slope is V.
These sums count net rotations and net displacement. They
are distinct from the number of exposures.

Put uᵢ = Σⱼ≤ᵢ sⱼ. For i before j use the **signed**
difference r = uⱼ−uᵢ. Expand half the trace of the ordered
product at p = 0. A term with no sign change has second
derivative −Σvᵢ² cos(Lm). Two changes at i and j give
−2vᵢvⱼ cos((L−2r)m) since the intermediate rotations
run with the opposite sign. More changes enter at fourth
order or above. Thus, writing K for minus that derivative,

    K = Σvᵢ² cos(Lm) + 2 Σᵢ<ⱼ vᵢvⱼ cos((L−2r)m),
    R = Lm E″(0)/V² = Lm K / (V² sin(Lm)).

These curvature comparisons use 0 < Lm < π. Exact agreement
with the continuous inertia at this order requires R = 1.
Matching its expansion through order m² gives the
[integer condition](Reading.lean)

    12 Σᵢ<ⱼ vᵢvⱼ r(L−r) = (LV)².

**No finite sequence in this class gives R = 1 over an open
interval of m.** Otherwise the entire functions Lm K and
V² sin(Lm) agree there and hence everywhere. At m = 2π
the former is 2πL V² and the latter is zero. This argument
leaves individual settings and different kinds of contacts
open.

## Shortest sequences

The [integer search](order.py) checks all 335922 words of
length one through seven, counting both orientations and
discarding nonpositive sums. No word through length five
passes. At six there are twelve solutions with L = 4,
V = 3. At seven there are 56 with L = 3, V = 4. The
replay checks the moment again by enumerating the closed
sign paths in the trace.

The six-visit example reverses the first rotation and uses
shifts (−1,1,1,1,0,1). A neutral launch returns to its
starting holder on the three-site ring. At f = 0 the
smallest angle over the three pitches and both contact
lines is .107327, below the intended .162249.

The seven-visit example reverses rotations one and three
and uses shifts (−1,1,0,1,1,1,1). Its K is
10 cos(3m)+8 cos m−2 cos(5m). The first error term is
of fourth order. The full phased walk and the scalar
trace agree on all twelve eigenangles of the three-site
register to within 10⁻¹¹.

| f | R−1, one visit | R−1, seven visits | Seven-visit impulse | Continuous comparison |
| ---: | ---: | ---: | ---: | ---: |
| 0 | −.00054849 | −.000004875 | .16478227357 | .16478260848 |
| −1 | −.00006317 | −.00000006465 | .11853784403 | .11853787178 |

The continuous column uses √((3m)²+(4p)²) at p = 1/36.
The [count test](order.py) measures the angle using triples
at four times the original waits. Moving all the charged
rotations to the same end leaves six conjugated rotations
of angle magnitude p. The triangle inequality on the unit
three-sphere of determinant-one rotations gives
E ≤ 3m+6p, so 4E < π/2 for both settings. At f = 0 it gives
.16478227336 to .16478227379. At −1 it gives .11853784384
to .11853784422. Both exclude exact agreement.

The seven-visit word has another problem. At p = 0, π/2,
π and 3π/2 its half trace is cos(3m). At π/2 and 3π/2
only the path with all six possible changes survives.
At π each moving slot contributes a minus sign. Four
distinct pitches therefore reproduce the same low angle.
The three-site comparison alone misses this degeneracy.

## Require one net step of neutral travel

To avoid multiple zero-pitch copies of the neutral line
over the full periodic momentum interval, require V = 1.
Then L must be a multiple of six by the integer condition.
It is even. Reducing the sum on the left before multiplication
by twelve modulo two gives the product of the shift sums
on the even and odd uᵢ. One sum is even because V is odd.
Hence L²/12 is even and L is a multiple of twelve.

At length twelve all rotations would be forward. More
generally for a forward sequence the kernel r(L−r) is a
circulant on the L positions. Its second difference is
−2 plus 2L times the indicator at zero. Its constant eigenvalue is
L(L²−1)/6 and its other eigenvalues are
−L/(2 sin²(πj/L)) for j = 1 through L−1. The sum over
i before j is therefore at most V²(L²−1)/12, too small.
Length thirteen cannot give the required parity.

At fourteen there is one reversal. Rotate it to the start.
The [enumeration](bounds.py) joins the two seven-slot
halves by their shift sums and evaluates every quadratic
cross term. Exactly 188 words meet both integer requirements.
One example moves on slots 1, 8 and 14 with shifts 1, 1
and −1. At zero bias only sixteen of the 188 improve
|R−1| over the ordinary visit. The comparison gap from
the threshold is at least .00000884 in the 45-digit
calculation. For every one of those sixteen the **higher**
orbital price at p = 2π/7 gives a principal angle at most
.310962, below the intended .486746. This is a finite
seven-holder counterexample to identifying the intended
line by the smallest phase magnitude. It does not exclude
distinguishing lines by additional records inside a period.
