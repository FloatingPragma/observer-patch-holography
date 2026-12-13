# Which sweep phases can the charge readers recover?

**The charge readers recover all 25 eigenphases modulo 2π per
six-count sweep, up to one common shift for each preparation.**
The holders use coherent launches and terminal charge reports at
counts 6 and 12. Any common shift cancels on every later comparison
of equal duration within the same sector. The absolute rest assignment
and the individual whole turns of an unwrapped frequency remain open.

[Two preparations](STAGGERED.md) · [Reader](tomography.py) · [Spacings and errors](tomography.json) · [Tests](test_tomography.py) · [Finite algebra](ChargeReading.lean)

## Experiment

Use the [same tree, fixed exterior and electric writes](STAGGERED.md#who-reports-what)
on Level 1, release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
Keep the backgrounds separate. The 25 holders from 0 to 14 include
40 at position 12. Each counts continuing records after release.
Six matched counts make a sweep. Every comparison uses a fresh copy.
Only the path and priority data come from the acquisition.

Use every sharp launch eᵢ. For each i < j also prepare
(eᵢ+eⱼ)/√2 and (eᵢ+i eⱼ)/√2, where the second coefficient in the
last launch uses the imaginary unit. Each term includes the corresponding
reciprocal field. The reader needs calibrated relative phases and no
record of the alternative. Each holder reports whether it sees the
lower. Exactly one answers yes. The simulated banks include every
answer. The reader assumes a closed, repeated unitary on this
25-dimensional sector. Preparations with other stocks, hidden records
or a changing environment require a new test.

## Why one stop loses phases and two recover them

Write U for the sweep in path order. For an output row u of U or U²,
subtract half the sum of the two sharp probabilities from each
superposition probability. The results are the real and negative
imaginary parts of conjugate(uᵢ) uⱼ. This recovers the row up to a
phase, using its nonzero diagonal entry as pivot. The first stop
alone therefore permits arbitrary output phases.

Let A = D U and B = C U² be the recovered matrices with diagonal
unitaries D and C. Then B A† = C U D†. Divide entry (j,k) by Aⱼₖ.
Taking the ratio between k = j+1 and k = j gives Dⱼ/Dⱼ₊₁. Multiply
the ratios from the left end to recover all rows of U up to D₀.
The [phase lemma](ChargeReading.lean) checks uniqueness after the
row comparison. Both entries used at every step are nonzero. On a
path each neighbour transition has just one route in a sweep.
Every crossed contact transmits and all other visited contacts have
nonzero stay amplitudes.

This is also an obstruction to an absolute reading. Replace U by
exp(−iλ)U. A history of n matched sweeps acquires a common factor
exp(−inλ). It cancels in every terminal probability. Even intermediate
instruments chosen from earlier classical reports cannot distinguish
it, since each step acts on the density operator by conjugation.
A coherent alternative with a different charged duration and a
separately priced clock would change the experiment. The tests add
.73 radians per lower per count in the full generators. Every bank
agrees. Halving the exchange rate changes a probability by more
than .4. Conjugation preserves all sharp probabilities but changes
one coherent comparison by more than .5.

## Finite precision

The reader uses 625 settings per stop and 2⁵⁰ simulated trials per
setting. The seed in the [receipt](tomography.json) regenerates both
multinomial banks. Round each probability to nine decimal places
before sampling and put any discrepancy in the largest bin. With
N = 25 there are 4N³ frequencies across both preparations. A simultaneous
99% Hoeffding radius is √(log(8N³/.01)/(2 × 2⁵⁰)) + N × 10⁻⁹. These
are sampling calculations under ideal phase control.

Take the polar unitary V of the reconstructed matrix. Let t be the
radius plus the largest absolute discrepancy of V from any observed
probability in that preparation, rounded up to the next multiple
of 10⁻¹², plus 10⁻¹⁰ for numerical rounding. The upward step precedes
the path sum so a few last digits of the polar fit cannot shrink
the allowance below the measured discrepancy.
For any true U compatible with the frequencies, align each row to
match the phase of the corresponding diagonal of V. The error in
a diagonal probability is at most t and the error in an off-diagonal
product is at most 2√2 t. For r the smallest diagonal magnitude of V,
the aligned row error in Euclidean norm is at most

    a = (√(8N−7)+1/r)t/r.

Indeed the vector of products with the pivot has error at most
√(8N−7)t. The pivot magnitude changes by at most t/r. Divide by the
reference pivot. Apply the same rule to the two-sweep matrices with
the smallest diagonal magnitude of V² to obtain b.

Thus U is within a per row of D V and U² within b per row of C V²
for some diagonal phases. Use U² U† = U. Each entry is an inner
product of unit rows, with error at most a+b. Comparing to D V gives

    |Dⱼ − Cⱼ conjugate(Dₖ)| |Vⱼₖ| ≤ 2a+b.

The adjacent phase difference is bounded by the sum of the resulting
bounds for k = j and k = j+1. Add along the path from the middle.
The larger accumulated bound plus √N a is an operator norm bound ε
after a common phase adjustment. Each eigenvalue of either unitary
lies within ε of the other spectrum, by expanding its unit eigenvector
in the other orthonormal eigenbasis. The angular radius is 2 asin(ε/2).
All 25 arcs are disjoint, hence each contains exactly one eigenphase.
A spacing carries twice the angular error.

### Reading the directed spectrum

For each multiplier exp(−iω) take ω in radians per sweep, increasing
in the direction of **decreasing** multiplier argument. The receipt
keeps the list of spacings sorted by size and also gives the 25
`relative_phases` in order of increasing ω. Start at the line just
after the widest gap and assign it zero. The other entries reconstruct
the corresponding multiplier ratios by exponentiating −i times each
entry. This convention supplies no physical zero.

Write η for the angular radius above. The largest gap exceeds the
second largest by more than 4η. Even after deducting 4η the margins
are above 2.875 and 2.619 radians respectively. Thus every compatible
spectrum has the same starting line. Each relative angle differs from
its true value by at most 2η, since only the line and its reference
enter that difference. The reader stops if the widest gap is unresolved.
A common price shift preserves the list. Complex conjugation leaves
the sorted spacings unchanged but reverses the directed spectrum,
changing at least one anchored angle by over .25 radians in both
preparations. The coherent comparisons distinguish the two signs.

| References | Angular error per sweep below | Smallest circular spacing in radians per sweep |
| --- | ---: | ---: |
| −1, −2 | .001591 | .009107 to .015470 |
| 0, −3 | .001351 | .003271 to .008672 |

These are spacings of the finite path with both ends present.
The interior dispersion in the [sharp experiment](STAGGERED.md) is
a different comparison.

## Can one undisturbed species label split these modes?

Require a linear tag to commute with the sweep and with the sharp
yes/no lower detector at the left endpoint. This tests a proposed
label preserved by both operations. By the [contact reordering](GUIDE.md#why-the-recorded-priorities-allow-this-comparison)
we can conjugate the sweep to visit the rightmost contact first and
continue left. The cyclic moves needed for this ordering miss the
left endpoint. The diagonal phase adjustment also preserves its
projector.

In that basis U sends eⱼ into the span through eⱼ₊₁. Its coefficient
at j+1 has magnitude √pⱼ, where pⱼ is the local transmission probability.
The endpoint detector forces the tag to act on e₀ by a scalar. Solve
for eⱼ₊₁ from U eⱼ and earlier positions. Commutation propagates that
scalar to all positions. The [Lean induction](ChargeReading.lean)
checks this implication given the transmitting step. In particular
a sharp tag in this class cannot assign two species to the two
branches. This criterion does not establish a lepton family, spin
or a comparison between different exterior sectors.

The columns e₀, U e₀, …, Uᴺ⁻¹ e₀ form a triangular array in the
reordered basis. Column k has new component of magnitude
√(p₀⋯pₖ₋₁). The absolute determinant is therefore the product of those
magnitudes. The smallest singular values in the two native runs are
about 2.1 × 10⁻⁹ and 2.5 × 10⁻⁹. Exact cyclicity alone gives poor
numerical conditioning. The two-stop experiment uses all the
holders to avoid that inversion.
