# Does the live exchange implement the static clock?

**A single equal-price exchange fails this test.** B can
reproduce the entire [work operator](CONTACT.md) on the
receiver inputs. When the measured exchange runs for one
count, C finds the apparatus outside its starting port with
probability .172746 on the low pair. The static release would
keep it there with certainty. This compares terminal records
at the same booking. It does not depend on fitting a common
time unit to two different protocols.

## A work identity on every input

Give C the lower address, a coherent uniform choice of twelve
directions and a symmetric near or far input of one neutral
single with a vacancy. Write V for adjoining the two uniform
controls, P = VV† and R = 2P−I. In the far arm apply the
signed permutation Tⱼ of the [charge comparison](CONTACT.md)
for direction j. Write D for this controlled operation. Then

    S = D X D†,      K = V†SV = Σ (Tⱼ+Tⱼ†)/24,

where X exchanges the two neutral words. Thus S² = I and
g(I−K) equals M on all 120 inputs. B can read the negative
exchange flag after D† and multiply its probability by 2g.

On a unit input x with Kx = cx the part of SVx outside P
has squared norm 1−c². One [v4 contact](../../SPEC.md)
between D† and D gives

    U = exp(−ig)(cos g I + i sin g S),
    ‖(I−P)UVx‖² = sin²g (1−c²).

This argument applies to every self-adjoint involution
with that compression. There is no choice of the other
columns that avoids the loss. For c = cos(π/5) and g = π/4
it is .17274575. The [full replay](pulse.py) constructs
permutations, acts on the two words using the original
neutral release and reads all 24 controller paths. The
[tests](test_pulse.py) also compare the complementary
norm for a sharp input and a complex superposition.

## Prepare the input without the static clock

Start at the identity address with controller sign R = +1.
Measure S, then R, alternating for 3072 sign readings.
Keep a final positive R and at least three quarters agreement
between successive signs, including the initial sign. This
uses two-outcome projections preserving coherence within an
outcome. Resolving the direction, side or address separately
would change the preparation.

For a K eigenvector use the orthonormal pair Vx and
(SVx−cVx)/d with d = √(1−c²). In that plane R is diagonal
with signs + and −. The matrix of S has diagonal c, −c
and off-diagonal d. Either measurement agrees with the
preceding sign with probability (1+c)/2 regardless of the
sign. The flips are independent conditional on c. Return
requires an even number. Sum the binomial probabilities of
even counts up to a quarter of the total. Count the other
even and all odd paths as separate refusals. Direct
enumeration checks every path at two, four and six readings.

The [spectrum](CONTACT.md) gives top weight 1/60. Other
responses are at most (√5−1)/4. Their agreement rate is at
most .654509. The top rate is .904508 or greater. For n
readings the probability of even parity at the top is
(1+cⁿ)/2. Subtract at most exp(−2n(.904508−.75)²) for
too few agreements. For any other response the acceptance
is at most exp(−2n(.75−.654509)²). Weighting by 1/60 and
59/60 gives an unwanted fraction below 6 × 10⁻²³ among
successes. Within the top pair each retained history acts
as a scalar. Thus propagating the normalized top projection
of the identity has trace-distance error below 10⁻¹¹.
The computed yield is .00833333. This is a measurement
procedure with a supplied controller.

## Count the phase on the live contact

C compares a visit against idle. In a visit apply D†, run
the neutral exchange once, restore D and apply R. Use three
matched counts for each controlled charge finger, including
parking. The inverse uses three active comparisons and the
forward uses one. Use two counts on an odd neutral finger
outside P to realize R, or park it for the idle control.
The visit spans nine counts of C under the stated convention
that booked permutations and basis changes add no release
intervals. A comparison of the two branches includes these
same slots. The release count and the visit count are distinct.

The switch ledger resets each live coupling to zero between
actions. In units of 2g the four entry means of the first
visit are .5, .0954915, .5 and .1727458. Each exit returns
the same contribution since the active generator preserves
its own mean. The exchange entry of visit four is .0358093.
The sum of positive switch costs is a resource even when
the signed sum vanishes. The setup supplies the coherent
routers and measurements. The ledger prices the active
neutral comparisons, excluding the manufacture and erasure
of the apparatus.

With F = RU put δ = acos(sin g c). The determinant of
−i exp(ig) F on the plane above is one and its trace is
2 cos δ. The two-dimensional recurrence gives the return
amplitude at visit t

    zₜ = exp(it(π/2−g)) (cos(tδ) − i cos g sin(tδ)/sin δ).

The probability of return to P is |zₜ|². Removing the
reflection makes four visits return with certainty. The
reflected protocol gives .892034. Both have the same first
reading. A return flag after just one visit cannot distinguish
these two clocks.

The component with greater weight has phase advance
in magnitude e = g−asin(sin g c) per visit, with coefficient
(1+cos g/sin δ)/2. Divide the other coefficient by this one.
Their ratio is at most (√2−1)/(√2+1) for the booked g.
Consequently the argument of zₜ differs from −te modulo
2π by at most the arcsine of this ratio. B and C measure
(1+Re zₜ)/2 and (1+Im zₜ)/2 against idle at 1, 4, 16, 64,
256 and 1024 visits. Add the tangent angle of a disk of
radius √8 times the probability allowance. Intersect the
windings on 0 to π/2 and require a unique interval at
each count.

The [replay](__main__.py) uses two million simulated trials
per setting. For seventeen proportions the simultaneous
99% Hoeffding allowance is √(log(34/.01)/(2n)) + 10⁻⁸,
including preparation error. An independent neutral transfer
and the negative flag give a first contact work interval
.147655 to .152683 in phase units. The first return has
1,654,321 hits. The timing interval is .176204 to .176551
radians **per nine-count visit**. There is no equality of
the two units. The decisive comparison with static evolution
is the predicted loss of the controller port.

The return prediction uses only the calibrated g and the
negative flag for c. Subtract sin²g (1−c²) sin²(tδ)/sin²δ
from one. Bound sin²(tδ) by its midpoint value plus or minus
t times the half-width of δ. The two held settings give

| Visits | Predicted return | Direct propagation | Hits |
| ---: | ---: | ---: | ---: |
| 3 | .98026 to .98631 | .983504 | 1966805 |
| 7 | .94458 to .95905 | .951566 | 1903754 |

## Can more finite bookings give the exact static phase?

Consider any bounded finite circuit with algebraic preparations,
unitaries and instruments, equal-price v4 exchanges at integer
counts, and electric holds at rational phases in radians.
Include coherent controls and bounded classical branching.
Require unconditional terminal probabilities, with all failures
counted. On this class the relative phase of the static low
line against idle at any positive integer count cannot be
read exactly in both quadratures at unit visibility.

To prove this choose the normalized top projection of a
sharp address. Its coordinates are algebraic by polynomial
interpolation on the finite spectrum of K. Allow that input
even if its preparation is expensive. Equal-price exchange
matrices have algebraic entries after separating the common
field phase. Choose a common denominator D for the rational
field phases of the whole circuit. Each path amplitude is a
Laurent polynomial in z = exp(i/D) with algebraic coefficients.
Conjugation on the circle replaces z by its inverse. Each
unconditional probability therefore has the same form by
summing products along finite histories. This also applies
to the complex number f(z) reconstructed from the two
quadratures by doubling the probabilities and subtracting one.

By [Hermite–Lindemann](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/dalag.pdf#page=24),
z is transcendental. If |f(z)| = 1 then the Laurent polynomial
f times its conjugate reciprocal equals one identically.
Otherwise clearing the negative powers gives a nonzero
algebraic polynomial vanishing at z. The highest exponent
of that product is the difference of the largest and smallest
exponents of f and has nonzero coefficient. Hence f = a zᵏ
for a single algebraic a of modulus one.

At count t the target is exp(iπβ) for the irrational algebraic
β = −t(1−cos(π/5))/4. Equality would give a logarithm of a
equal to β log(−1) − ik/D, choosing log(−1) = iπ. For k
nonzero this makes a nonzero algebraic number a linear
combination of logarithms of algebraic numbers with algebraic
coefficients, contrary to [Baker's theorem, Theorem 1.6](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/dalag.pdf#page=24).
For k zero the [Gelfond–Schneider theorem](https://www.cambridge.org/core/books/abs/irrational-numbers/gelfondschneider-theorem/BEB195D155B5E21FC90467893CFBEE6E)
excludes the algebraic value a.

This excludes an exact deterministic implementation in that
gate class. It gives no positive lower bound on approximation
error with increasing resources. It leaves out joint pulses
with unequal electric prices, postselection with renormalized
probabilities and a separately declared continuous generator.
The static law remains a separate construction. Neither clock
identifies a physical electron.
