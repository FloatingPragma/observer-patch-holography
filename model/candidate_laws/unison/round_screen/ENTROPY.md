# Maximum randomness on completed Arc records

**1 and 2a.** Home 0 and the last home received matching active record
digests on all six preparations. With the declared response and Gaussian
noise, the pooled opening variance interval is **1.439–1.619** at 95%.
The nominal value is 1.5. The pin makes the common position observable,
but that mode alone leaves both the cold and hotter controls compatible.
The result concerns the opening ensemble and the choice of reference.

[Six records and controls](entropy.json) · [Reader](entropy.py) ·
[Independent likelihood check](test_entropy.py) · [Base argument](../randomness/README.md)

## What is measured

Use every active pass through the true stop T. Subtract the response to
each recorded load transfer and the pulse. The [Arc comparison](FIELD.md)
includes both local pin columns, the opening edge average, rates and the
closing edge reading. Its split contrast, which selects the allocation,
is independent of the opening quadratures and of the other noises.
Conditional on the load path, the stacked remainder has the form

    R = M X + ε,     Cov(ε) = K > 0.

K includes all measurement recoil and imprecision. M and K use the
calibration alone. X is an integration variable. For each unit eigenvector
e of MᵀK⁻¹M with eigenvalue λ > 0 form

    U = eᵀ Mᵀ K⁻¹ R / λ,     n = 1/λ.

For T ≥ 1 the opening pin has full position rank and the first rate adds
all momenta. Thus each of the N/2+2 corners contributes two directions.
At T = 0 none are visible. The program whitens sequentially from a
deterministic opening with both unknown coordinates retained as response
columns. The tests compare this with a dense calculation for all twelve
Level 0 modes and check the lost rank upon removing the common pin.

Under an independent Gaussian opening of variance a, the U are independent
normals of variance a+n. Whitened components orthogonal to the response
have the same law for all a. Invert the central chi-square range for
Σ U²/(a+n). Pooling assumes independent runs with a common variance.
These overlapping checks use the same development data.

| Comparison | Directions | 95% interval | Log likelihood of 1.5 over 2.914, nats |
| --- | ---: | ---: | ---: |
| All six through the stop | 4,284 | 1.439–1.619 | 227.70 |
| Only the first pass | 4,284 | 1.433–1.637 | 186.72 |
| Only the common mode through the stop | 12 | 0.417–8.551 | 0.82 |
| Seed 1801 alone | 24 | 1.626–7.540 | −1.46 |

For [the finite bins](MEMORY.md), the norm error of the standardized
estimates is at most 0.12682. Indeed whitening the rounding errors and
projecting onto the response columns multiplies by factors √(n/(a+n)) ≤ 1.
Independent imprecision bounds the squared norm by
`Σ 2s(Δ/2)² T(E+2q)` for E edges, q corners, width Δ = 2⁻¹².
The drive bit and allocation signs are exact. Compatible analog pivots
lie within 8,703–8,752 for a = 0.5, 4,320–4,354 for 1.5 and 2,603–2,630
for the hotter control. Only the middle range fits inside the central
4,104.48–4,467.31 interval. This uses floating-point linear algebra and
rounded ideal tapes. The cutoff certificate concerns the nominal law.

## Two precise A3 statements

Use the completed public active journals and their joint copy as a
determining cover with positive weights. Every scored patch contains the
openings, T, transfers, pulse and full field columns. Let σ be the Arc law,
C the number of opening nonsingles and v = 3/2. A reference τ uses independent
uniform three-valued loads instead of the seven-label opening. Both use the
same priority distribution, fair splits, stopping rule, hand, delivery,
geometry, pin, timing, pulse and response calibration.

**Same thermal preparation.** Keep v in τ. Then the density ratio on
every patch is (15/7)ᴺ 5⁻ᶜ, by dividing the opening probabilities. With
E C ≤ 2N/7, σ uniquely minimizes the weighted relative entropy to τ by
the [opening argument](../PREMISES.md#a3-and-the-choice-of-reference).
This also holds on the common capped, binned implementation retaining the
opening, including timeout. The reference already fixes all conditional
meter laws in this version.

**Hotter preparation.** Instead give τ the product Gibbs opening
proportional to 2^(−number/2), with variance w = 1/2 + 1/(√2−1).
On the ideal journals allow correlated competitors ρ within the support,
subject to these ensemble conditions at each size.

1. Eρ C ≤ 2N/7.
2. Prρ(T ≥ t) ≥ Prσ(T ≥ t) for every positive t.
3. At each available T require Eρ[U² | T] ≤ v+n for each direction,
   or the corresponding sum bound within each equal-λ subspace.

The log ratio is the opening term N log(15/7) − C log 5 plus

    ½ Σ [log((w+n)/(v+n)) − (1/(v+n) − 1/(w+n)) U²].

The expectation of this last term under σ at fixed T is
`d(T) = ½ Σ (r−1−log r)`, r = (v+n)/(w+n), with d(0) = 0.
Removing the known forces reduces each length to the same undriven
experiment. Shorter observations are marginals of longer ones, so d(T)
is nondecreasing by data processing and bounded by the opening divergence.
Condition 3 bounds the competitor's conditional expectation from below
by d(T). Conditions 2 and 1 then give

    D(ρ ‖ τ) − D(σ ‖ τ)
       = D(ρ ‖ σ) + (Eρ − Eσ) log(dσ/dτ) ≥ D(ρ ‖ σ).

Equality at the minimum fixes every determining marginal. Copies do not
multiply the data likelihood. This hotter comparison requires the ideal
columns. A test robust to rounding alone cannot transfer the minimizer.

**What is supplied.** The variance and opening budgets are chosen to
match the intended preparation. The survival constraint uses the intended
load process. Without it, if allocation probabilities may vary, tilting
paths at fixed opening and priorities by exp(−d(T)) lowers the conditional
cost whenever d(T) varies. Without the variance bound the hotter conditional
reports cost less. The six records contain 1,242 nonsingles among 4,260
homes versus expectation 1,217.1. Neither that count nor the intervals
prove exact ensemble inequalities. A classical Gaussian model has the same
likelihood here. The argument selects no pin, physical clock or spacetime
and gives no uniqueness on incomplete local inboxes.

Replay with `python -B -m model.candidate_laws.unison.round_screen.entropy`.
