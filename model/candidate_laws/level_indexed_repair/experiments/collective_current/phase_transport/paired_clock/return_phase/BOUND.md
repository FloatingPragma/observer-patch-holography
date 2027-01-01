# How much does hidden memory change the clock test?

**At 16 dimensions an unequal clock costs less than the smallest unequal clock at 12.** On the same 27 receipts at A, the least mean energy above ground in units of h/T is

| Autonomous sharp predictor | Equal gaps | Unequal gaps |
|---|---:|---:|
| 12 through 15 dimensions | 5.5 | 9.5 |
| 16 through 26 dimensions | 5.5 | 7.5 |
| Unrestricted finite dimension with a return of the prepared state at T | 5.5 | 7.5 |

The unequal column minimizes over allowed shapes. For the specific ratio 1,1,2 the minimum is 7.5 in **any** dimension admitting it, even without a state return. Without a return an [independent inequality](UNRESTRICTED.md) gives at least 6 for arbitrary unequal shapes in any dimension. The exact minimum beyond the table remains open.

Use the [same hypotheses and records](SPACING.md). A reads its payer slot and position in the intake. Three positive gaps repeat, L is their sum, and T=4L refers only to A. The predictor is closed, has one time-independent Hamiltonian and answers a fixed query with certainty, with no outside tick index, feedback or new input. Extra unoccupied dimensions are allowed. None of these energy costs has been measured on the physical apparatus.

The [fixed 1, 1, 4 spacing](EXTRA_LEVELS.md) costs at least
9.5 even without a dimension bound or a return assumption.
That calculation also bounds the effect of imperfect answers.

## 2a · The extra four positions

Use sixteen equally weighted levels 0 through 15 in units h/T, starting in their equal superposition. The sixteen Fourier positions at spacing T/16 are orthogonal. Sample the positions numbered 0,1,2 modulo four, which gives gaps 1,1,2 in these fine steps. Assign each sampled position its reported answer, group equal answers into one projector and label the four unused positions arbitrarily. The four starts are translates by multiples of L. The whole state returns at T.

**Why this is optimal for the shape.** On all 24 books the [reader](extra_memory.py) finds different answers separated by each of 1 through 15 fine steps, for every permutation of the gaps. Undoing the earlier evolution makes the first sixteen fine-step translates mutually orthogonal, even though A does not read every fine step. Thus the [uniform interpolation argument](ENERGY.md) with d=16 gives 7.5 and at least sixteen dimensions.

**2b · Can the other books reject it?** In the four [85-book comparisons](../period_bounds/README.md), give A each permutation of 750,750,1500 and keep B and C uniform at 1000 or give them the same pattern. All six assignments meet every listed order constraint with periods 12000, keeping A, B and C dates fixed across trials. They use proposed units. The number 12000 has no physical status.

## How much return do the books force?

Count each type of gap separately between two credits. For example a span containing two gaps of type a, one of b and one of c has formal lag (2,1,1). In **every** retained word the [reader](extra_memory.py) checks all 57 formal lags of pairs whose indices differ modulo twelve. Each lag occurs at least once with different certain answers. Such a pair has orthogonal supports. By time independence every pair with the same lag has orthogonal supports, even if their answers match. This reasoning uses only equalities of lags. Additional coincidences between different formal lags for special clock shapes preserve the argument.

Take any pure component of the preparation and write R for the unitary advance by T. Components with positive mixture weight give the same certain answers. Group the first 24 vectors by their credit index modulo twelve. The twelve groups are mutually orthogonal. If the component fails to return up to a phase, the first two vectors of each group are independent, requiring at least 24 dimensions. Thus every component returns below dimension 24.

**Dimensions 24 to 26.** The first three groups also contain a third vector, at credits 25 to 27. If the first three iterates of R were independent, the same would hold in each of these groups since every time translation commutes with R. That requires at least 27 dimensions. Otherwise the initial vector and its first return span an R-invariant space of dimension at most two. Decompose the initial vector in eigenvectors of R on this space. Each eigenvector is a linear combination of the first two iterates. At each of the first twelve positions its translate therefore gives the same certain answer, since both original vectors do. Each eigenvector then returns up to phase, reproducing every later answer. H commutes with R, so different return eigenvalues have zero energy cross term. The original mean energy is a weighted average of the returning means.

## A lower bound for every returning predictor

First consider a pure preparation returning up to phase. If a mixed state returns, diagonalize the return unitary on each eigenspace of the density matrix. Every component with positive weight gives the same certain answers and returns up to phase. Apply the bound to each component relative to its lowest occupied energy, then average. The actual ground can lie lower.

The occupied energies relative to the lowest are nonnegative integers in units h/T. Orthogonality at L,2L,3L gives four residues r modulo four of weight 1/4 each. Within a residue write the levels r+4n and let pₙ be their conditional weights. As in [the twelve-position proof](SPACING.md), summing the overlaps at g+kL against the four Fourier phases gives

    Σ pₙ zⁿ = 0     at z = exp(2πi x),  x = g/L for each of the three gaps.

Write μ=Σ n pₙ in this residue. The total mean is 3/2 plus the **sum** of the four conditional means. We prove μ≥3/2 for unequal gaps. If any x≤1/6 the two-position [energy bound](ENERGY.md) gives μ≥1/(4x)≥3/2. Otherwise let x,y,z be the three fractions, each greater than 1/6.

**Two low levels.** The three vectors with components √pₙ times exp(2πi n t) at t=0,x,x+y are orthonormal. Hence pₙ≤1/3. The two rows at levels 0 and 1 of the resulting isometry have a two-by-two Gram matrix with diagonal 3p₀,3p₁ and cross magnitude σ√(p₀p₁), where

    σ² = 3 + 2 Σ cos(2πx) = 1 − 8 cos(πx) cos(πy) cos(πz).

Its largest eigenvalue is at most one and at least (3+σ)(p₀+p₁)/2 by the quadratic formula. Thus p₀+p₁≤2/(3+σ).

**Two distinct fractions.** Choose different fractions and let v,w be their unit phases, conjugating any with negative imaginary part. Conjugate moments vanish as well, and distinct fractions cannot be complementary since the third is positive. Divide each vanishing moment by its phase squared, subtract and divide by v−w. The terms at n≥3 have absolute coefficients at most n−2, and the term at n=2 vanishes. Therefore, writing m=Im(v+w),

    μ ≥ 2−2p₀−p₁ + |p₀(v+w)+p₁| ≥ 2−(2−m)p₀−p₁.

For m≥3/2, the individual bounds p₀,p₁≤1/3 suffice. For 1≤m≤3/2 use (2−m)(p₀+p₁)+(m−1)p₁. Thus it suffices to choose m≥1 and

    m ≥ f(σ) = (9−5σ)/(6−2σ).

**Checking that choice.** If the largest fraction is at least 1/2 then σ≥1 and p₀+p₁≤1/2, so m≥1 suffices. Two different smaller fractions lie in [1/6,1/3] and give m≥√3. If the smaller two coincide at x, choose one and the largest, giving m=sin(2πx)+sin(4πx)≥1 by concavity on [1/6,1/4] and the endpoint values.

Otherwise the largest fraction is below 1/2 and σ≤1. If all three are distinct, take the smallest x and the middle y. Then 1/6≤x≤1/3 and 1/4≤y≤5/12. If cos(πy)≥1/√8, m≥√3/2+√7/4>3/2. Otherwise σ²≥1−√3/2 since z≥y. Now m≥(√3+1)/2>f((√3−1)/2)≥f(σ).

If two fractions are equal to x, use one of them and 1−2x. For 1/4≤x≤5/12 put u=−cos(2πx). Then σ=|1−2u| and m=(1+2u)√(1−u²). For 0≤u≤1/2, replace the square root by 1−u². The difference from f(σ) after multiplication by 1+u is u(1/2+u−3u²−2u³)≥0 by concavity of the bracket and its endpoint values. On [1/2,√3/2] the concavity of m gives the chord bound m≥√3−(u−1/2), above the tangent bound f(σ)≤3/2−2(u−1/2)/3.

This proves the returning lower bound. The first construction attains it.

## Why dimensions 13 through 15 do not reduce 9.5

Every residue needs at least three occupied levels by the three orthogonal vectors above. Below sixteen dimensions some residue has exactly three. Its square matrix of amplitudes forces equal weights. The [equilateral argument](SPACING.md) now applies to this residue alone. The least common denominator D of the fractions is divisible by three, none of their numerators is divisible by three, and this residue costs μ≥D/3.

* For D≥12, the sum of the four means is at least 4+3·1.5>8.
* For D=6, the shape is 1,1,4. Within each residue three equally spaced orthogonal translates separated by 1/6 give μ≥2 by the [same interpolation](ENERGY.md).
* For D=9, shapes with a numerator one give μ≥9/4 from that single gap. The only other shape is 2,2,5. Put θ=4π/9 and k=n−2. For every integer k≥−2,

      k ≥ −1/3 + (3/2) sin(kθ) − 2 sin(2kθ).

  For |k|≤2 this follows from sin(θ) in [0.95,1], sin(2θ) in [1/3,0.36] and sin(4θ) in [−0.7,−0.6], using the first two alternating sine bounds at π/9 and 2π/9 and the cosine bound at π/18. At k=3 both sine terms with their signs are negative. At k≥4 use the sum of absolute coefficients. Both sine averages vanish by the 2/9 and 4/9 moments. Hence μ≥5/3 in every residue and the sum is at least 3+3·5/3=8.

D=3 gives only equal gaps. The twelve-dimensional 1,1,4 clock attains the unequal minimum of 9.5.

Run `python -IBS extra_memory.py` with Python 3.11 or later. The reader checks the recorded witnesses and clock assignments. The inequalities above are analytic.
