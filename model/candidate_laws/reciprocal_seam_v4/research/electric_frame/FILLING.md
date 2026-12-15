# How do the ordinary and loaded banks compare?

## A finite reference

At every one of 4 × 4 × 4 periodic sites fill the 120 second
seats with lowers. Leave the first seats empty. This supplies
7,680 charges from donors. Use the [material crossing](METERS.md)
and the [occupied rotations](../turn_pairs/OCCUPATION.md).
The preparation supplies the inventory, equal terminal wire
prices, controlled routing and a common sequence of settings.
The following work is the change from this sharp preparation.
It excludes provisioning the donors and fixed wiring.

Turn on all shifts together by a factor r. In the two-rail
formula pair the columns by the unitary part of the transfer.
This basis is independent of r. The [calculation](ramp.py)
reduces one occupied column at each pitch to

    H(r) = [ m    rb ]      b = g√κ/3,
           [ rb  −m  ]      (x,y) initially (0,1).

Here m ranges over all prices in the [address table](CONTACT.md).
The reduction is for counting. Every site gets the same ramp.
For j from 0 to L−1 with L = 2048 use a = (j+1/2)/L and
r = 10a³−15a⁴+6a⁵ for one matched count. Include the first
switch from zero and the last to one. Each switch contributes
2b Δr Re(x̄y). At the end E = √(m²+b²). The positive occupation
is |(E+m)x+by|²/(2E(E+m)). A missed column costs 2E in excess.

| Preparation | Expected positive occupations |
| --- | ---: |
| Switch directly to full strength | 1183.92586 |
| 32 intervals | 8.085 rounded to three decimals |
| 2048 intervals | 7.7733652 × 10⁻¹¹ |

The initial mean is −6031.857895. The final mean is −8939.908637.
The controller receives 2908.050742. The computed excess above
the lowest filling is 1.634 × 10⁻¹⁰. A [three-step check](test_readers.py)
uses full address matrices on each pitch type.

## An integer upper bound

The [independent calculation](certificate.py) sums an upper
bound on the positive occupations with their multiplicities.
Each zero cosine in a pitch triple accounts for two sine
orientations. The probability of any missed occupation is at
most the expected number. No independence is needed.

Use fixed-point unit ε = 2⁻⁶⁴. The [rational bracket](../flux_turns/confinement.py)
for π/4 has both endpoints in one bin. Integer roots round
down. In the address table each offset has error below 2ε.
Multiplication by g and truncation give error below 5ε in m.
Since √κ ≤ 6, b has error below 4ε. The midpoint polynomial
is evaluated as a single fraction with error below ε. Hence
rb has error below 7ε and the matrix error is below 16ε in
operator norm. Both matrix norms are below 3. Integrating the
difference between the two unitary evolutions bounds the
one-count propagator error by 16ε.

Evaluate the order-32 exponential on the incoming column by
Horner's rule. Each of four real coordinates has rounding
error at most ε per stage. The vector error from these stages
is bounded by 2ε times the sum of 3ᵏ/k!, at most 2ε exp(3).
The unitary Taylor remainder in operator norm is at most
3³³/33! < ε by the integral formula. For incoming norm at most
two the total step error is below 128ε. The exact propagator
preserves the error norm, so induction gives 128Lε and keeps
each incoming norm below two.

Taking the integer root for E adds less than ε to the error
in the norm of (m,b), giving total error below 10ε. The
positive direction (E+m,b) then has vector error below 20ε.
The integer denominator rounds down from √(2E(E+m)) with
the rounded E. Since E rounds down it also bounds the rounded
direction norm from below. The program checks a lower bound
of 1/4. Normalizing the two directions thus costs at most
2 × 20ε/(1/4) in norm, with at most a further factor two
from the incoming column. Round the numerator modulus up
and the quotient up, then allow 1024ε for the direction
and 128Lε for propagation. Zero coupling is exact. Squaring
and summing bounds the probability of any miss by
7.77336548 × 10⁻¹¹.

## What does the impulse cost?

For each pitch p write dₚ = (m, gu/3, (g/3) sin p), omitting
the three sine terms on even inputs. The norm is Eₚ. For a
quarter-step translation from p to q let o be the dot product
of their unit vectors. The normalized rail operators square
to identity and their anticommutator equals 2oI. Thus on a
negative p column the normalized q mean is −o and the part
sent to the opposite p space by the normalized q operator has
squared norm 1−o². Applying the q evolution for t counts
and undoing the kick gives

    first work = Eₚ−E_q o,
    net work = 2Eₚ(1−o²) sin²(E_q t).

Summing at t = 4 gives 247.703219 for the kick and 265.721833
for the reversal, or 513.425052 for the ideal reference.
These numbers apply to the exact filling. For the finite ramp
the trace distance from the ideal determinant is at most the
square root of the miss bound. Each mean energy therefore
differs by at most twice that distance times 7680 × 3. The
[extra lower](METERS.md) reduces the reversal work by .25751.

## Count the difference on the prepared banks

The incident zero pattern has b = 0. Its second rail stays
filled exactly throughout the ramp. The kick translates whole
pitch blocks. After reversal only that initial block enters
the zero-pattern reader. Call its 120 evolved columns Y.
Append the actual supply column v on the first rail before
the same evolution to obtain the loaded bank. For each
reader effect F the reference mean is tr(Y†FY). Subtracting
that mean leaves precisely the evolved extra column's
expectation. No spectator count is discarded.

For either bank with occupied columns X the counting
polynomial is det(I+(z−1)X†FX). This follows by applying the
two-output instrument to every column, weighting each hit by
z in the overlap and taking the determinant of those overlaps.
Diagonalizing X†FX gives the law of a sum of independent
Bernoulli variables. The [replay](occupied.py) samples both
counts. For the spin reading F uses (I+D₁)/2 on the second
rail, including half weight on even addresses.

Use two million trials per bank and setting. Each difference
has 120+121 factors per trial. A simultaneous 99% allowance
over 34 differences is √(241 log(68/.01)/(2n)) + .00005.
The final term covers the supply leakage by the pure-state
trace distance. The two-pitch inference gives m from .1493513
to .1505749 and m/s from 2.17830 to 2.19755. On the third
axis the ordinary joint plus mean is 57.647155. The loaded
means are 58.423564 and 57.729123 in opposite directions.
The simulated differences .775862 and .0742645 each meet
their withheld intervals with counting uncertainty. These
are count differences on whole banks. No individual detection
is tagged as belonging to the added lower.
