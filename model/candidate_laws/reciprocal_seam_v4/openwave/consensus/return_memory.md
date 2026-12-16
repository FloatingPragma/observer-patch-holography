# How much memory do the returns require?

**An exact 770-sweep return needs at least 386 real linear coordinates
in any autonomous realization of the real score.** A separate test
tolerant of errors constrains the ordered comparison. Neither test
turns a finite record into an unlimited history.

[Binary detector and timing](screen_return.md) · [Rank checks](test_return_memory.py) ·
[Single wing](current_rank.md) · [Clock coverage](../rest_reference/clock_coverage.md)

## 2a · One-sided records on a fixed clock

Use the four central taps of the sharp-start reader on a supplied
4H+8 path. Delay n costs 2n continuing records, apart from preparation
and readout. For H=26 or 770 the taps start at 54 or 1542, respectively.
Use the same registration, weights, reference and matched clock for
every delay. Put wₙ = Re Wₙ. If wₙ = ℓ Tⁿ v in r real dimensions,
the matrix (wᵢ₊ⱼ) for i,j = 0,…,k−1 has rank at most r by factoring
through ℓ Tⁱ and Tʲ v. This includes fixed linear evolution with
finite active memory, even with losses. Sums and products of scores
can require direct sums and tensor products. The bound is on the
combined reader, with no claim of r separate holders.

**Exact rank k whenever 2k−2 ≤ H.** By the [return formula](../row_28/guide_current.md),
w₀=1, w₁=−1/4. Put uₙ=−8wₙ₊₂. For independent A,B distributed as
Beta(1/2,3/2), Beta(3/2,1/2), respectively,

    u₂ⱼ = E[(AB)ʲ],      u₂ⱼ₊₁ = E[A(AB)ʲ].

Indeed u₀=1 and the consecutive ratios are (2j+1)/(2j+4) and
(2j+3)/(2j+4), the beta moment recurrences. Given the unordered
values a,b, their two assignments have weights proportional to
(1−a)b and (1−b)a. Put t=√(ab). The conditional mean of A is

    m = ab(2−a−b)/(a+b−2ab) < t

almost surely, since the numerator of t−m is t(1+t)(a+b−2t).
Choose ±t with probabilities (1±m/t)/2. Its moments are exactly uₙ.
Its support is infinite, so the mean square of any nonzero polynomial
is positive. Thus in (−8wᵢ₊ⱼ) the block i,j≥1 is positive definite.
The first diagonal is −8, giving a strictly negative Schur complement.
This proves the claim, including k=14 and 386.

**Resolution matters.** For the unscaled k by k matrix L, entry error e
preserves full rank if ke‖L⁻¹‖∞ < 1 by the geometric series. Exact rational
inverses certify the following sufficient limits.

| Last sweep | k | e on each real return |
|---:|---:|---:|
| 10 | 6 | 0.000016 |
| 26 | 14 | 7.1 × 10⁻¹² |
| 28 | 15 | 1.09 × 10⁻¹² |

The numerical replay error below 10⁻¹² does not certify rank 386 on
rounded records. Erasing interference gives zero reconstructed score.

## 2a · Ordered comparisons on one common blank

Now require the different delays to give one joint kernel,
Im ⟨Aᵢ Aⱼ⟩ = Im Wᵢ₋ⱼ. Same-clock stationarity supplies this
identification in the guide construction. On n consecutive stops the
skew matrix has +1/2 above and −1/2 below the diagonal on nearest
neighbours and zero elsewhere. Multiplying by i and conjugating by
successive powers of −i gives the symmetric chain with entries 1/2,
whose sine eigenvectors give cos(kπ/(n+1)), 1≤k≤n. For even n the
least singular value is sin(π/(2n+2)). A skew error bounded by e per
entry costs at most (n−1)e in operator norm by row and column sums.

| n | Sufficient e | Sufficient error per binary probability |
|---:|---:|---:|
| 26 | .00232 | .00005 |
| 770 | .00000264 | .00000006 |

The last column uses the [reader bound](screen_return.md) 6δ+8δ² with
δ=√53 times the probability error. These are simultaneous tolerances
given exact timing and calibration. Full rank requires D(D−1)≥n for
Hermitian taps on a common D-dimensional space, even with different
unitary pullbacks. In a basis diagonalizing the blank only off-diagonal
entries contribute to the imaginary trace. External memory or different
copies addressed separately must be counted. Independently measured
one-sided lags alone need not have such a joint realization.

## 2b · What a fixed prefix cannot decide

Even for the [limiting scalar](../row_28/current_field.md) at one
station, take positive integer multiples of a fixed delay in the flat
normalization. Removing the common factor gives 1/n². The shifted
matrix has entries 1/(i+j+1)² = ∫₀¹ xⁱ xʲ (−log x) dx, positive
definite at every size. No single fixed finite linear memory with the
same clock and reader gives those exact scores for all delays.

A changing external schedule, nonlinear postprocessing or varying
conversion from ticks to delay can break the one-sided factorization.
A finite counter can reproduce any finite list then change its answer.
The Level 202 journals certify initial reports and constrain opportunities
for comparisons. They contain no such long-guide scan. The constructive
limit uses a proved rule on growing preparations with increasing clock
coverage, a stronger premise than agreement on a prefix.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_return_memory"
~~~
