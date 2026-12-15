# How can the scale rule out a cheaper address?

## From bookings to a cubic graph

In one arm the charge occupies one of 16 pairs of A and B
banks. Each has 12 bearings with a home and a tip. Give each
seat a five-bit address and a hand j modulo 20. The
[graph](graph.py) has 491,520 vertices. For each undirected
edge from a to b with unit forward phase u, the two endpoints
contribute

    g |x_b − u x_a|²

to the work of a normalized column x, with g fixed by the
[neutral dimer](../../SPEC.md#the-local-comparison). The reverse
phase is conjugate. Sum the contact generators throughout
each exposure. The hand can propagate in both directions.

Even j has two forward neighbours. On one address bit the
two-by-two signed adjacency has rows (1,1) and (1,−1). Its
norm is √2. Read the bits in order 0 through 4 and back.
Every odd j has one forward neighbour. Each vertex thus
has three neighbours. The first five single links also
carry the five successive [weak port phases](../port_motion/ORDER.md)
around a fixed pole. The charts and the choice of pole are
supplied. Their product is the phase around five oriented
faces, since the radial edges cancel. On signed thirds Q this
is i^Q in the forward routing convention. The calculation
checks the product for every pole. This realizes the proposed
quarter turn up to orientation. Conjugating it exchanges the
two senses below without changing the prices. The remaining
signs and address reflection are design choices.

At the fifth single link apply S controlled by the address.
Each of the 32 routes is a signed matching, with a fixed
seat allowed between distinct hand positions. At the final
single link apply R, positive on address zero and negative
elsewhere. All other single links preserve the seat.
Let F denote the normalized product of the five binary
mixers. Every address has amplitude 1/√32 from address zero.
The ordered product of normalized links round the hand is

    W = i^Q R T,       T = F† S F.

The product describes the boundary of the spectral problem.
It makes no assumption that a stock takes twenty ticks to
complete a circuit.

## The two reflection sectors

Let V insert a column into address zero. Both T and R are
Hermitian involutions. The compression X = V† T V is the
mean of the 32 routes. For X y = x y and a normalized y,
put v = V y, s = √(1−x²), b = (T v − x v)/s. Then v and b
are orthonormal, R is diagonal with entries +1 and −1,
and RT has rows (x,s), (−s,x). Orthogonal input eigenvectors
give orthogonal planes. The two boundary phases are
i^Q (x ± i s). A launch at v has equal weights on them.
The orthogonal complement of all those planes lies outside
address zero and is invariant under T. There R = −I, so
the only other phases are ±i for odd Q.

At launch phase q = 2π k/16, the five bank signs, five
angular matchings, five internal bridges and five onward
bridges enter with the same coefficient. The last twelve
routes cancel in pairs. Conjugate the B tip by a minus sign.
With A the [twelve-port adjacency](../port_motion/ports.py),
D = 1 − exp(iq) and C the two-seat matrix with diagonal I
and off-diagonal −A/5, this gives

    X = (5/32) [ C   D* I ]
               [ D I  −C  ].

The square has diagonal blocks (5/32)² (C² + |D|² I).
The [full graph check](test_graph.py) compares the compressed
matrix with each Fourier block of the fixed guide. Its
spectrum lies strictly inside (−1,1), since ||A|| ≤ 5
and |D| ≤ 2. The controlled sign change replaces D by 3D/5.

## How low can the hand go?

Each forward block is unitary times √2 or 1. Change basis
successively at the hand positions to absorb the unitaries
except at closure. For boundary phase exp(iφ), the remaining
ring has alternating weights √2 and 1. Resolve the ten pairs
by phases p = (φ + 2π l)/10 for l = 0 through 9. The squared
modulus of the cross term is |√2 + exp(ip)|². The energies
relative to disconnected seats are

    g (3 ± √(3 + 2√2 cos p)).

At position zero every line in that ring has weight 1/20
by the equal magnitudes on the two sublattices. The lowest
energy increases with absolute principal boundary angle.
The visible minimum for a given x therefore uses |asin x|.
The hidden angles have magnitude π/2 and cost more. Without
the cap turn, two duplicate B bank lanes with opposite
amplitudes have zero overlap with address zero. They give
a full eigenvector at angle zero, cheaper than the visible
line. [The direct test](test_graph.py) applies the entire
30,720 by 30,720 wave generator to this vector.

For |Q| = 3 the [angular spectrum](../port_motion/ORDER.md)
has largest absolute eigenvalue 5c with c = √((1+1/√5)/2).
Its multiplicity is two. The minimum uses k = 0 and
|x| = 5(1−c)/32. There are four tied lowest modes, two
angular columns on each bank. Only A is prepared at rest.
For the three colours |Q| = 1, each off-diagonal two-step
entry except the antipode sums two paths. The loop between
them bounds two faces, giving magnitude 2|cos(7π/10)|.
The antipodal entry vanishes. The row sum of |A²| is thus
5 + 20|cos(7π/10)| < 16.76 < (5c)². Hence the colour
has a larger minimum relative to its own matched bypass.
The [gross work comparison](BILLS.md) gives a different order.

The dispersion exclusion also follows from the spectrum.
Write u = |D|². The low price above the bypass is proportional
to the increasing function

    1 + √2 − √(3 + 2√2 cos(asin(√z)/10)),
    z = (5/32)² ((1−c)² + u).

For t = asin(√z) between 0 and π/2 the derivative of
−cos(t/10) with respect to z is proportional to
sin(t/10)/sin(2t). This ratio increases since a cot(a)
decreases on (0,π). The outer negative square root of the
decreasing affine radicand is increasing and convex in
−cos(t/10). Thus the secants from rest increase strictly.
The [Lean identities](Reading.lean) check the reflection
norm, two-site determinant, reference subtraction and
common-speed obstruction under the stated scalar hypotheses.
