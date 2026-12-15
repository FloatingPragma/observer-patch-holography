# Can three depths share one calibration?

**2a · No three positive integer depths reproduce the
relative spacing of the electron, muon and tau.** The
test allows any common positive multiplier and any
common additive price. It needs no Planck tick. It
assumes that each assignment uses the smallest positive
rest line of the same guide with only the depth changed.

Let e, μ and τ stand for the three rest energies. For a
linear energy scale with an offset the quantity

    R = (τ−e)/(μ−e)

does not change. The [NIST CODATA table](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)
lists the muon to electron mass ratio as 206.7682827(46)
and the tau to electron ratio as 3477.23(23). Use the
wider ranges [206.76, 206.78] and [3476, 3479]. They put
R between 16.88696 and 16.90319. This sensitivity check
was made after the clock test. It uses no fitted depth.

## Covering arbitrarily long registers

Write σₙ for the smallest singular value of the
[internal matrix](SCALE.md) and Aₙ = 2ⁿ σₙ.
The same norm bounds give 3/2 < Aₙ ≤ 2. Thus σₙ decreases
strictly with depth. For a tighter estimate take wⱼ
proportional to 2⁻ʲ, normalized, and let J reverse
the order. Summing the geometric series in the inverse
gives

    ⟨Jw,T⁻¹w⟩ = (2^(n+1)/3) (1 − 3n/(4(4ⁿ−1))).

Indeed the ith entry of T⁻¹w is proportional to
2ⁱ Σⱼ₌₀ⁱ 4⁻ʲ, with indices starting at zero.
This matrix element bounds the operator norm from below.
Since n/(4ⁿ−1) decreases, for every n ≥ 8 use

    3/2 ≤ Aₙ ≤ (3/2)/(1−6/(4⁸−1)).

For depths one through seven use the integer determinant
bounds and round square roots outward with integer square
roots on a grid of 10⁻¹⁰.

## A finite comparison

The depths for τ, μ and e in order must be a, a+b, a+b+d
with a, b and d positive integers. Form

    u = 2^b A(a) / A(a+b),
    v = 2^(-d) A(a+b+d) / A(a+b),
    R = (u−v)/(1−v).

For b ≥ 5, R ≥ u ≥ 24. For smaller b use that R
increases in both arguments since u > 1 and v < 1.
The [rational calculation](audit.py) covers the eight
cases a = 1 through 7 or a ≥ 8, four values of b and
nine cases d = 1 through 8 or d ≥ 9. On this last tail
use zero as a lower bound for v and 2⁻⁹ times the upper
ratio bound as its upper bound. These 288 boxes cover
all remaining triples. Each gives R below 16.791 or
above 16.998.

The [independent check](test_ends.py) diagonalizes the
scaled inverse on a finite sample that crosses each
tail boundary. The universal claim uses the interval
argument. It does not extend to different species
couplings, a nonlinear energy reading or another
excitation family.

```sh
python -c "from model.candidate_laws.reciprocal_seam_v4.research.paired_ends.audit import spacing_test; print(spacing_test())"
```
