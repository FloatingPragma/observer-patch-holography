# Exactly how many frequencies can the three paired reports distinguish?

**On the uniform preparation, the three comparisons contain exactly 296 distinct cosines, including the constant, with a sum of real ranks of 593.** Once the frequencies are known, the first 296 exact matrices, from sweep 0 through 295, determine every later one. A single common shift of all sweep phases is invisible.

[Observer experiment](response_action.md) · [Upper count](spectrum_bound.py) · [Certificate](spectrum_bound.json) · [Character checks](test_spectrum_bound.py) · [Lower count](test_response_rank.py) · [Direct numerical check](test_response_spectrum.py)

## 2a · Which records have this spectrum?

Use the [six live holders](six_radii.md) 288–291–290–481–483–480 and the uniform reference I/729. This is the Level 4 follow-up on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. All six count two continuing records per sweep including waits. The within-guide electric phase is common. Use fresh copies to compare the two signed colour answers at release and n sweeps later, in the same basis. Let Zᵢ give +1 for the specified ray and −1 otherwise. With F the A then B sweep, write

    Zᵢ(n) = F⁻ⁿ Zᵢ Fⁿ,
    Gᵢⱼ(n) = (9 Tr[Zᵢ(n) Zⱼ]/729 − 1)/8.

This is the centred and normalized product mean. Average receiver and sender orders. Fold reflection partners with three rows (e₀+e₅), (e₁+e₄), (e₂+e₃) divided by √2 in a matrix V. The result is Cₙ = V(G(n)+G(n)ᵀ)Vᵀ/2. The order average is essential.

Replace each observable by (3Zᵢ+I)/√(8·729), then take the same three folded combinations. In an eigenbasis of F collect their three matrix entries at each ordered eigenvector pair into a complex vector y. Taking the real part after symmetrization gives cos(nθ) Re(yy†), where θ is the phase difference. The reversed ordered pair cancels the imaginary part. Thus

    Cₙ = Σₓ Tₙ(x) Wₓ,       x = cos θ,       Tₙ(cos θ) = cos(nθ).

Each Wₓ is a real positive semidefinite sum of outer products of real and imaginary parts. The sum of the three observables is conserved because every contact exchanges colours. Consequently Wₓ kills (1,1,1) at x ≠ 1. Its rank is at most two there and at most three at 1.

## 1 · Which phase differences can enter?

The calculation uses the actual representation of site permutations on all 729 colour words. The seven irreducible types occurring are labelled by partitions of six. The sweep is a sum of permutations and commutes with path reversal R. The table gives the two dimensions **per copy** of each type.

| Type | R even | R odd |
|---|---:|---:|
| 6 | 1 | 0 |
| 51 | 2 | 3 |
| 42 | 6 | 3 |
| 411 | 4 | 6 |
| 33 | 1 | 4 |
| 321 | 8 | 8 |
| 222 | 4 | 1 |

For reproducibility, let Mᵣ be the permutation space of words with populations r. For each λ in the table pad to three rows and take the alternating sum of the six Mᵣ characters with rᵢ=λᵢ−i+σ(i), omitting negative populations. This is the fixed-population form of the [Frobenius character formula, §29.1](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec_full.pdf#page=155). The [integer check](test_spectrum_bound.py) also verifies it directly for this use. It counts all fixed words for all 720 permutations. Each virtual character has positive degree and squared norm one, hence is irreducible. They are mutually orthogonal and their span contains the full word character. There can be no missing type. Character linearity also gives traces for every power of the sweep and its product with R.

Three selection rules limit the list.

1. Each folded report preserves reflection parity. A report at a single site commutes with permutations of the other five. Each block between two irreducible copies is therefore an intertwiner for that subgroup. Its space has dimension given by the restricted character inner product. The test sums over all 120 permutations fixing one site and checks this dimension against the number of common shapes after deleting one corner, as in the [branching rule, theorem 3.22](https://math.berkeley.edu/~ltomczak/notes/Mich2022/RepSn_Notes.pdf#page=47). A zero rules out that pair even before folding. For self pairs of types 6, 33 and 222 the dimension is one, so the map on the permutation factor is scalar and adds only the constant.
2. Type 51 is the five-dimensional sum-zero space E of site vectors. Type 411 is its exterior square, verified by the character (χ(σ)²−χ(σ²))/2. Each transposition S has exactly one negative direction on E. The turn (I+iS)/(1+i) acts as −i there and one elsewhere. On the exterior square the turn is the exterior square of that same turn because at most one factor can lie in the negative direction. This holds through their product F. For a specified site decompose E into the invariant site direction h and its orthogonal complement W under permutations of the other five sites. The two exterior factors are h∧W and ∧²W. The character check verifies that the trivial representation, W and ∧²W are inequivalent irreducibles. Therefore a single-site map from 51 to 411 is proportional to wedging with h. An eigenvector can connect only to a pair containing that vector in a common eigenbasis of F and R. After cancelling this shared factor the phase difference comes from a reflection-even mode of 51, already counted by 6 to 51.
3. On 411 a single-site map is a linear combination of the identity and projection to h∧W. For unit h that projection applies |h⟩⟨h| to each of the two factors and sums. It can change at most one eigenvector at a time. A nonzero phase difference therefore comes from two same-parity modes of 51, already counted. Summing over the two sites of a folded observable preserves both restrictions.

## Exact count by integer polynomials

Write D=32. Twice each turn is (1−i)I+(1+i)S, so DF has Gaussian integer entries on every fixed-population space. Compute traces of (DF)ʳ with projectors (I±R)/2, then take the alternating character sums. For two surviving blocks with the same parity call the resulting traces aᵣ and bᵣ. For all pairs of eigenvalues λ,μ of the unscaled sweeps, form roots D²(λ/μ+μ/λ). Their nth power sum is

    Σⱼ binom(n,j) (D²)ⁿ⁻ʳ Re(aᵣ conjugate(bᵣ)),        r = |n−2j|,  0 ≤ j ≤ n.

This follows by expansion and unit modulus. The two terms with opposite exponents are conjugates. At most 8×8 roots occur in any one block pair. Newton identities recover its monic integer polynomial from at most 64 power sums. Start with X−2048 and take the least common multiple with each square-free polynomial. This counts coincidences exactly, including across different sectors. The [receipt](spectrum_bound.json) lists the incremental degrees and SHA-256 of the comma-separated coefficients in descending order. The degree is **296** in X=2048x. The polynomial excludes x=−1.

The [independent lower bound](test_response_rank.py) uses the product identity TₐTᵦ=(Tₐ₊ᵦ+T₍ₐ₋ᵦ₎)/2. Its 593 by 593 Gram determinant is 39298 modulo 65537, so it is nonzero over the rationals. Every Wₓ of rank r contributes at most r to that Gram rank. The upper limit is 3+2·295=593. Equality forces every listed cosine to appear, rank three at 1 and rank two elsewhere. Since T₀ through T₂₉₅ form a basis of polynomials through degree 295, their evaluation on these distinct nodes is invertible. This proves the all-lag prediction for exact records.

**Resolution and scope.** [Numerical diagonalization](test_response_spectrum.py) groups cosines within 10⁻⁹. Visible cosines are separated by more than 6.63×10⁻⁶. The smallest retained singular value before forming the Gram weights is above 2.2×10⁻⁷. The spectral sum agrees with direct powers at sweeps 20 and 100 within 10⁻¹². These are computational checks. The exact count gives no finite-noise guarantee for reconstructing all weights, nor for assigning an observed line to a particle. It applies to the stationary tracial reference, the specified schedule and folded colour comparison. It establishes no proper-area or gravitational response.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.spectrum_bound"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_spectrum_bound" "$m.test_response_rank" "$m.test_response_spectrum"
~~~
