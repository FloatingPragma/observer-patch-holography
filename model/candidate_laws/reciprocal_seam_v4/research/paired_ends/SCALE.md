# Why every integer depth misses the electron scale

**2a · The smallest positive price at zero pitch is
outside 440 to 760 keV for every positive integer depth**
if each continuing record takes one Planck time and the
phase gives energy by the quantum frequency relation.
This includes the [sampled depths](README.md) and does
not require a scan for a preferred depth.

## Two bounds without simulation

In [the rest experiment](TRANSFER.md) let S be the down
shift on n ports and T = I−2S. The smallest positive price
above the store is (π/16)σ where σ is the smallest
singular value of T. Squaring the two-bank generator gives
TT† and T†T in these units. Each energy occurs on both
spin labels. At n ≥ 2, deleting the first row and column
of TT† leaves a tridiagonal matrix with diagonal 5 and
neighbouring entries −2. Its spectrum lies above 1 by
the sine eigenvectors on a finite open path. Interlacing
puts every other singular value above 1.

Since Sⁿ = 0, the inverse of T is the sum of (2S)ʲ for
0 ≤ j < n. Its first column has squared norm (4ⁿ−1)/3.
Summing the squared column lengths gives
(4ⁿ⁺¹−4−3n)/9. The squared operator norm lies between
these numbers, and σ is the reciprocal of the operator
norm. Consequently

    9/4^(n+1) < 9/(4^(n+1)−4−3n) ≤ σ² ≤ 3/(4^n−1).

The [integer check](audit.py) independently locates σ²
inside the tighter bracket. For x = a/b, b positive, the
leading minors of TT†−xI multiplied by b to their order
start at 1 and b−a. Each next term is (5b−a) times the
previous one minus b² times four times its predecessor.
The bracket contains only the first root for n ≥ 2.
Its upper endpoint is below one and the sign changes
there or earlier. The single-pair case gives σ = 1.

## Applying the clock premise

Use [the v4 convention](../../openwave/row_02/slow_release.md#what-the-clock-converts)
and the [phase conversion](../../openwave/row_02/planck.py).
A phase πσ/16 per count gives hσ/(32 e τ) in eV,
where h is Planck's constant, e the elementary charge
and τ the seconds per count. The π cancels. The
[NIST CODATA table](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)
gives a Planck time of 5.391247(60) × 10⁻⁴⁴ seconds and
an electron rest energy of 0.51099895069(16) MeV.
Use the wider clock interval [5.39, 5.40] × 10⁻⁴⁴ s as
a sensitivity test.

* Up through n = 72 use the lower bound on σ² and the
  longest tick. The equivalent exceeds 760,209 eV.
* From n = 73 use the first-column upper bound and the
  shortest tick. The equivalent is below 439,722 eV.

The [Lean proof](Scale.lean) checks the integer implication
after squaring and clearing denominators. In the exact SI
ratio h/(32 e τ), write τ = t × 10⁻⁴⁶ s. The numerator
becomes 662607015 × 10³² and the denominator
32 × 1602176634 × t. Any value in the excluded interval
would satisfy both inequalities of the theorem.
The spectral argument and clock premises are given here.
A second calculation uses the [ordinary conversion and
tighter bracket](test_ends.py).

This is a test of the single rest line with its given
reference, phases and clock. The experiment neither
establishes that clock for the guide nor rules out a
different price for an excitation on another construction.
