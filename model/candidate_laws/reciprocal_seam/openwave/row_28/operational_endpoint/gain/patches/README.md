# Two receivers can resolve every free line on Level 2

The owners of seams (0,64) and (317,319) can each recover the same 93
stationary frequencies from one supported launch in the exact simulation.
**No two different lines have the ratio required by any patch.** Even
allowing finite beats, an exact match requires proportional frequency
combinations. Taking the third and fourth harmonics of a hand, for
example, puts 3/4 into the detector. It gives no independent clock test.

[Replay](read.py) · [Receipts](record.json) · [Tests](test_patches.py)
· [Gain](../README.md) · [Horizon premise](../../README.md#which-premise-would-identify-the-horizon)

## Two supported launches

These are follow-up simulations on the registered complete Level 2
chart of observer 0, release `20261203-electric-seams-v1`, seed
2026120113. The receipt binds the manifest and archive by SHA-256.
The corner census gives W = 160 face units. For an indicator u of
k corners, a = k/6 and X = Cu. The [rim sum](../../README.md)
measures J = XᵀK⁺X. The proposed rate ratio satisfies
q² = J/a = 1−k/960. Test every k from 1 through 959, including
counts which the chart might lack. The only rational q are j/8,
j = 1,…,7, since 960 = 15·8² and 15 is square free.

| Search | Corners | Rim edges | J | q | Closest pair | Absolute gap |
|---|---:|---:|---:|---:|---:|---:|
| Rational q | 420 | 56 | 315/8 | 3/4 | 12 / 24 | 7.927–7.929 millionths |
| All k | 11 | 9 | 10439/5760 | √(949/960) | 71 / 72 | 12.9–13.4 billionths |

Both winners were chosen **after** the search. Each has a single oriented
rim. Balance one −3 stock on it with three +1 stocks off it and connecting
flux paths. Other sites are neutral. Tour the −3 stock once by full
exchanges. The original stocks return and the electric change against
parking is 3X. Release with equal magnetic preparations. Divide the signed
electric differences by three. The registered free step gives 187 successive
readings on each seam and the rim sum, starting at release.

The rim sum verifies the degree-93 annihilator by a squared norm and
returns J. At a single seam s, the same triangular inversion of the
electric sequence returns mⱼ = eₛᵀ(K/9)ʲX. Since X has no kernel
component, these moments sum at most 93 geometric sequences. The
93 by 93 matrix (mᵢ₊ⱼ) starting at i=j=0 has full rank modulo
65521 in all four traces. Thus every positive mode contributes at
each receiver. Moments 0 through 185 determine the monic recurrence
uniquely. The chart supplies its coefficients independently and the
last moment passes the exact recurrence check. The record contains
the initial readings and hashes of all four rational traces.

Order the positive principal phases by increasing frequency, starting
at 1. Exact polynomial signs isolate all 93 eigenvalues λ of K on its
range. The [cosine bounds](../lines.py) enclose the phases given by
18(1−cos φ) = λ. For each of the 4,278 ratios r below unity, the
nearest q must occur at one of the two integers bracketing 960(1−r²)
within the census. The script checks those neighbours and every rational
target by interval arithmetic. Ratios at least one miss by over 0.0001.
The gaps above are ideal separations. No stability under measurement
noise is assumed.

## Integer turns and beats

An independent check for rational q = m/n in lowest terms uses
cos(nφᵢ) = cos(mφⱼ), necessary even with phase reversal or extra turns.
Evaluate the two Chebyshev polynomials on I−CᵀC A⁻¹/18. Delete one
factor for the constant mode in each characteristic polynomial. Their
gcd has degree zero modulo 65521 for all seven targets. The polynomials
are monic with invertible denominators there, so the resultants are
nonzero over the rationals too. A supplied pair 3δ, 4δ with cos δ = 63/64
passes this coincidence test at 3/4.

There is a stronger result for this chart. **The 93 phases and 2π are
linearly independent over the rationals.** Here is a certificate for
arbitrary finite rational combinations, including beats.

1. Put t = λ/9 and z = exp(iφ), so z + 1/z = 2−t. The primitive
   polynomial for the 93 positive t has full degree and distinct
   factors modulo 31 and 47. Their degrees are (3,13,34,43) and
   (2,39,52). No proper positive subset sums agree. Thus the polynomial
   is irreducible over the rationals and its Galois group is transitive
   on the t. Their sum 47097385829/818148870 is nonintegral. If any z
   were a root of unity, all t would be algebraic integers and their
   rational sum would be integral.
2. On the 93 inverse pairs of z the group acts by permutations and
   possible inversions. Frobenius at 31 has a 43-cycle, isolated by
   raising it to the product 3·13·34. The action on pairs is primitive.
   A nontrivial invariant partition would have 3 or 31 equal blocks
   of size 31 or 3. A 43-cycle could neither permute these blocks
   nor act within them.
3. Modulo 53 the t factors have degrees 25, 34, 34. For each monic
   factor f of degree d, the norm of the quadratic discriminant
   t(t−4) down to the prime field is f(0)f(4). Its quadratic character
   decides whether the d-th power of Frobenius fixes or inverts the z
   over that factor. The signs are +, −, + respectively. Hence the
   850th power fixes all t and inverts precisely 34 pairs.
4. Consider the subgroup fixing every t. It acts diagonally by signs.
   Having identical signs for all elements of this subgroup is an
   invariant equivalence relation on pairs, by normality. Primitivity
   and the partial inversion force singleton classes. In any relation
   ∏ zᵢ^bᵢ = 1 with integral bᵢ, apply every such sign change. For a
   fixed j, multiply the resulting equations each raised to its sign
   at j. The terms at every other i cancel, since the two sign
   characters differ. Thus zⱼ raised to the subgroup order times bⱼ
   is 1. No zⱼ is a root of unity, so every bⱼ vanishes. Exponentiating
   a rational phase relation after clearing denominators proves the claim.

For the Frobenius step, all reductions used have distinct t roots
away from 0 and 4 and therefore distinct z roots. One way to see why
the finite-field permutation occurs in the Galois group is to interpolate
the indicator of its orbit of the ordered root tuple. Sum the products
of one-variable Lagrange indicators over the orbit. The coefficients
are rational by invariance, with denominators invertible at the chosen
prime since the roots remain distinct and the leading coefficient is
a unit. On reduction the indicator is 1 on the tuple and remains 1 on
its componentwise p-th powers. That permutation therefore belongs to
the orbit.

Consequently a rational ratio requires proportional coefficient vectors,
including the turns. An irrational algebraic ratio is excluded by the
[algebraic exponential test](../LINES.md). These conclusions apply to
the common free-step parameter. They leave open proper time transfer,
independently calibrated matter clocks, and any limiting construction.
No Level 202 frequency census or vacuum strength follows here.

From the repository root run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint.gain.patches.read
python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_28/operational_endpoint/gain/patches
~~~
