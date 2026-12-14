# Can another colour singlet carry the measured negative charge?

**It can carry the charge. Its two-visit price is too high to
supply a second state at the [stationary minimum](duration.md).**
This completes the comparison on the eight receiving holders for
a single net negative unit, neutral under the common SU(3) colour
action, at each fixed inventory of vacancies and singles.

[Bounds and measurements](singlet.py) · [Receipt](singlet.json) ·
[Independent colour and inventory checks](test_singlet.py) · [Replay](README.md#replay)

## 1 · Exhaust the possible inventories

Use the [same preparations and two-visit reader](duration.md#2a--two-readings-of-one-released-lower).
In thirds of a charge unit a positive colour contributes 1, a
lower −3 and either an upper or a vacancy zero. With l lowers
the positive count must be 3l−3. At most eight seats are available.
Thus either there is [one lower and no colours](neutral_seats.md)
or there are two lowers and three colours. Supplied colours outside
the guide remain fixed. The singlet requirement is on the eight
receiving holders themselves.

For three colours the singlet is the normalized alternating
tensor. Invariance under diagonal SU(3) requires each colour
once. An interchange of two basis colours with a sign on one
is a proper unitary and forces opposite coefficients. Conversely
the alternating tensor transforms by the determinant. Use the
left-to-right order of the three positive seats. An adjacent
positive pair has exchange sign −1. A hop past another label
preserves the positive order. The [test](test_singlet.py)
expands all six terms on all 560 layouts and checks every
adjacent exchange.

The mean response over either two consecutive visits has the
spectrum of

    H = V + (π/8) Σⱼ (I−Sⱼ).

Here S includes the sign just derived. For a word with prefix
charge qⱼ in thirds through site j, the jth link reads
eⱼ = fⱼ+3+qⱼ, with fⱼ alternating f and −3−f. Indeed the
total charge is −3 and the exterior and donor writes are fixed.
The same mean sharp wait as before gives

    216 V = 2 Σⱼ eⱼ² − 7(f²+(3+f)²).

These are differences of registered contact costs. A changed
price per conserved stock could shift different inventories
separately. The following comparison uses the registered
action, with no such extra terms.

## Two bounds on all inputs

| f | Minimum Σ eⱼ² | Minimum two-visit mean in radians per count |
|---:|---:|---:|
| −1, −2 | 5 | .35228377 to .35228379 |
| 0, −3 | 10 | .34705378 to .34705380 |

**A bound from colour motion alone.** Fix the order of the five
noncolour labels. Keep terms involving at least one colour and
drop the positive exchange terms on the remaining pairs. This is
the sum of three path Laplacians restricted to alternating
three-position amplitudes, multiplied by π/8. A single occupied
end gives a hop. Two occupied ends give diagonal cost two because
the pair is odd. The alternating space is spanned by determinants
of three distinct path modes. Its minimum is therefore

    (π/4) Σⱼ₌₀,₁,₂ (1−cos(πj/8)) > .28982.

The tabulated electric minima then give a total above .09 for
every state. They follow by enumerating the choices of two
lowers and three positive seats. The neutral occupancies do
not affect them.

**Integer check of the tight bound.** First take vacancies on
all other seats. H is real with nonpositive off-diagonal entries.
For a strictly positive trial x the smallest eigenvalue lies
between the least and greatest ratios (Hx)ᵢ/xᵢ. Replacing a
minimizer by its absolute values cannot increase the form.
Multiply the two componentwise inequalities by this nonnegative
minimizer and sum. Its overlap with x is positive. The solver
only proposes x. The checker rounds to integers, checks
positivity, uses both endpoints of the bracket
3.141592653589793 < π < 3.141592653589794 and compares by
integer multiplication before accepting either endpoint.

With a fixed number of uppers, each layout carries a vector
of neutral orders. Replacing each vector by its norm can only
lower the form. A hop is a permutation between orders and
Cauchy–Schwarz bounds the cross term. Neutral exchanges add
positive terms. Uniform neutral amplitudes attain the scalar
minimum. This covers all four upper counts. The independent
1,680-word calculation keeps one upper explicitly.

## 2a · A sharp test of the price

Use Level 4, seed 2026120113, release `20261203-electric-seams-v1`,
manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The wiring and order support a simulated follow-up. Supply the
additional lower and three positive labels as a neutral addition
to the transferred inventory. At f = 0 prepare the sharp charge
order lower, positive, vacancy, positive, vacancy, positive,
lower, vacancy from 1950 through 4139. Keep the singlet coherent
and the compensating writes above.

Start at A. On fresh copies before A and before the following
B read the electric prices and the odd signs of each active
pair. Use the measured odd frequencies times twice the gain.
Retain all outcomes. The two-visit mean is 2.62635735.
Reduce the gain to π/64 keeping the alphabet, routing, colour
action, prices and visit order. The same sharp comparison
now gives −.02684199. The control demonstrates that the sign
depends on the dynamics. Allow 10⁻⁹ per calculated odd rate
and 10⁻⁸ on the mean including rounding. The bounds above
apply to the registered gain.

The result excludes the extra singlet at this minimum without
requiring identical charge motion. It allows excited branches,
longer paths, changed exterior preparations and signals sharing
colour with another region. It does not fix a price for creating
the conserved inventory.
