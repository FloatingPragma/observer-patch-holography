# Which single prices can a finite neutral battery pay exactly?

**Within the class below, any nonzero rest price paid exactly
for one transfer has magnitude h.** This result does not use a
particular battery topology or even its size. A pair alone can
pass at half that price. Finite precision cannot generally
distinguish exact payment from an arbitrarily good approximation.

[Actual battery](BATTERY.md) · [Integer calculation](resonance.py) ·
[Tests](test_resonance.py) · [Finite descent in Lean](Turning.lean)

## Which comparison is fixed?

Measure prices in units h, half the calibrated neutral exchange.
At rest the three direct and three displaced routes cancel
their signed contributions. Keep the store aligned with the
common diagonal. Replace only the seventh route by any finite-order
unitary U. The signed price c of a stationary transfer is an
eigenvalue of (U+U†)/2, possibly with reversed sign for a vacancy.
For U of order n use a period N = 2n to allow both signs.
Thus c is a cosine with T_N(c) = 1 for the Chebyshev polynomial
T_N. This allows values strictly between zero and one.

Assume that after removal of common scalar prices the neutral
battery has a real symmetric integer matrix L in these same
units. Equal signed comparison links, any finite graph of
unweighted neutral tag exchanges and sums of independent
such batteries qualify. Assume a nonzero amplitude between
a definite initial and final stock mode under an operation
that commutes with the total free generator. All other
records involved in the transfer must have the same energy
at the endpoints or be included in the integer battery.

Then a difference of two eigenvalues of L equals c. Indeed,
resolve the operation on the input and output battery energies.
Commutation kills a matrix element between unequal total
energies. If every such element vanished, transfer would
be impossible. The argument allows initial superpositions.
A zero *mean* switch bill alone does not establish commutation.

## Why is one unit forced?

Form the integer symmetric matrix D = L ⊗ I − I ⊗ L.
The signed price is one of its eigenvalues. On the real
kernel of T_N(D)−I every eigenvalue of D has magnitude at
most one. This follows by diagonalizing D. For real x > 1,
T_N(x) = cosh(N arcosh x) > 1. Parity excludes x < −1 too.

The kernel has an integer spanning set by rational elimination
and clearing denominators. Pick a unit c-eigenvector v. At
least one such integer vector z has nonzero inner product
with v, since v itself lies in the kernel. Every Dʲz is
integer and remains in the kernel. Its norm is at most the
norm of z. Only finitely many integer vectors fit this bound.

But the magnitude of the projection of Dʲz onto v equals
|c|ʲ times the initial magnitude. If 0 < |c| < 1 these
positive numbers decrease strictly forever. The
[finite descent lemma](Turning.lean) rules that out.
Consequently c belongs to {−1, 0, 1}. The sign and exclusion
of zero require the direction of payment and a resolved
nonzero price.

In the proposed guide U = iL₁ has order two. Its cap
therefore gives the two signed prices directly. The theorem
addresses the wider question of whether an alternative
finite-order cap could lower the positive price while
retaining exact neutral payment. The three-site battery
constructs such payment at one unit for single transfers.
Among simple connected unweighted one-tag graphs it is
also a smallest source for both that and twice that to
be available as single transitions. Two sites have only
one nonzero spacing. On three sites the triangle has only
one nonzero spacing too.

## What if the battery also carries electric fields?

Allow a fixed finite battery with matrix L + tE in contact
units, where L is as above and E is real symmetric with
algebraic entries. For example, take E diagonal with the
sum of squared integer fields in each charge word. The
specified parameters give h = π/8 and t = (1/108)/h =
2/(27π). This number is transcendental by
[Lindemann's theorem on π, Theorem 9.51](https://www.math.stonybrook.edu/~aknapp/download/b2-alg-inside.pdf#page=541).
This argument concerns the exact mathematical constants.

The proposed c is algebraic because T_N(c) = 1. Subtract
cI from the difference matrix for L + tE and take its
determinant as a polynomial in t. All coefficients are
algebraic. A nonzero polynomial of this kind cannot vanish
at a transcendental t. Its finitely many coefficients
generate a finite extension of the rationals, over which
any root would be algebraic and hence algebraic over the
rationals. Exact payment therefore makes the polynomial
identically zero. Setting t to zero recovers the integer
case. No simultaneous diagonalization was used.

The implication runs only one way. Adding a unit midpoint
field price to the three-site path gives determinant
−t(t+2)(t²+2t+8) at c = 1. This removes the unit transition
for every positive t. The detector must establish actual
payment on the chosen battery. The argument keeps the
guide and the storage diagonal matched as above. It cannot
remove an unknown electric offset in the price being tested.

## Two controls on the inference

**Pair ambiguity.** Replace U by exp(iπ/3) iL₁. This route
has order six and preserves the same spatial actions. Its
Hermitian part is M/2. The two rest prices relative to
the store are ±h/2. Promoting a single stock between the
bands costs h. The middle-to-bottom transition covers that
exactly. Paying either single change of magnitude h/2 by
the stated battery class is impossible. The exact test
intersects the characteristic polynomial of the difference
matrix with the allowed turn polynomial over the rationals.

**Precision ambiguity.** A path of n seats has a mode with
coefficients proportional to cos((j+1/2) kπ/n) at seat j.
Subtract the constant mode. Its price in contact units
is 4 sin²(kπ/(2n)), by the difference equation including
the two ends. These values become dense in [0,4]. The
[calculation](resonance.py) deliberately selects n = 752
and k = 173 to approximate the half-unit control. It sums
the squared adjacent differences and finds a detuning
of about 4.32 × 10⁻⁷ radians per count.

For the same two-count connector of strength g at detuning
δ, diagonalizing the two-level block gives success
g² sin²(2w)/w² with w² = g² + (δ/2)². The missed fraction
is below 10⁻¹² and the magnitude of mean switch work per
attempt is below 5 × 10⁻⁷. The contact fails the exact
commutation test despite that high success rate.

This is a finite design restriction. Changing the comparison
normalization, adding extra rest terms, allowing an arbitrary
battery tariff or leaving an unaccounted controller can
change the result. It fixes no dimensional energy scale.
