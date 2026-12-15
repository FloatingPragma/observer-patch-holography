# What can two observers measure about the steady source in finite time?

**288 and 480 can measure the steady mean of the two central scores using at most 242 continuing records per copy.** Both triples have that same steady score for every preparation. It is also the derivative of the exchange action for one fixed nonnegative duration profile. Neither equality requires observing a single history settle.

[Prepared comparisons](steady_source.json) · [Integer age weights](steady_window.json) · [Calculation](steady_source.py) · [Short windows](steady_window.py) · [Checks](test_steady_source.py) · [Exact horizon](test_steady_window.py) · [Six-way control](six_way.md)

## 2a · What to record

Use the [occupied Level 4 guide](six_radii.md) 288–291–290–481–483–480 indexed 0…5. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Supply equivalent preparations, aligned colours, a fixed exterior and the detector settings. This is a calculated follow-up. Start before A on 12 and 34. B serves 01, 23 and 45. Everyone counts two continuing records per sweep, including waits. There is no colour read during the delay.

1. Choose age j using the entry at index j in `pooled_positive` divided by its denominator. Use fresh copies. Wait j sweeps. A separate list of launched ages can audit the timing.
2. Use the [end comparison](exterior_balance.md) starting at A. The three questions have odds 1 to 4 to 1. Count a match following both mismatches as a hit and retain every launch in the denominator. If the pooled hit rate is f, report **17−432f**. The latest stop uses 119 sweeps plus four further counts.
3. On separate copies at the same age distribution use [repeat probabilities](live_source.md) r on the five live links at their own visits. Convert by p = 3−4r. Pool the outer two links for o, the next two for m and the central one for i. The end prediction is **o+m+i**. With absolute errors ε on repeat rates and δ on the unconditional flag, allow 12ε+432δ on this comparison. An error in the age distribution costs at most its total variation in each binary rate. Double the rate bounds for a difference of arms.

For the end protocol the instantaneous target at A is Q = (q₂+q₃)/2. With P = (I−Swap)/2 and T = (I+i Swap)/(1+i),

    q₂ = P₁₂ + 2 T₁₂† P₂₃ T₁₂,      q₃ = P₃₄ + 2 T₃₄† P₂₃ T₃₄.

The weights give the infinite Cesàro mean of this reading exactly in expectation. Each reading is linear in the ensemble. Pooling labels and computing their entropy is a separate operation. One trial does not estimate a probability to arbitrary precision.

## 1 · Why the time average becomes a positive price

For the identical-charge stock remove the common electric phase. Write F = BA and D(X) = F†XF. A bar denotes the mean over nonnegative powers of D. A unitary sweep preserves each constant component while the means of all other phases tend to zero. Thus a bar is unchanged under a sweep.

In the [live six-holder identity](price_reference.md#1--keep-all-six-holders-live) the outer price sum has weights −1/2 and 1 on two B visits a sweep apart. Taking the mean combines them to +1/2. The A pair sum has weight +1/2 and the centre has weight 1. Hence Q̄ = o+m+i. This resolves the [static profile obstruction](price_profile.md) only for the steady reading. The two transient launches in that test still disagree.

More explicitly, alter one sweep **after** the delay, keeping its input and the delay law fixed. Use the [calibrated interpolation](price_cycle.md) exp[−2ig(1+s w)P] on each visited link, g = π/4. Choose w = (1/2,1/2) on A and (1/2,1,1/2) on B. At zero s the steady expectation of iF†∂ₛF divided by 2g equals Q̄, with the common electric term removed. This is an exchange action derivative in visit units. A proper-time coupling would require an independent identification of these variations.

If w on a link is the mean of two fixed site gains h, then **h = (1,0,1,1,0,1)** works. The three independent [stationary changes](six_radii.md) require h₂+h₃ = 2, h₁+h₄ = 0 and h₀+h₅ = 2. Thus the mirror-symmetric solution is unique. Nonnegative h forces both zero entries. Changing only one central triple cannot implement these gains. Equal link angles still leave [clock assumptions](../row_27/steady_frame.md).

Each link carries energy current only on its inactive visit. The [balance equations](stress_balance.md) over the segment to its left, averaged over a sweep, give zero current on that visit. Hence the mean site score is the same at A and B. The averaged longitudinal momentum current is constant across all faces and equals the mean wall pressure o. With the reflection result below, E−S = 2d gives

    steady profile = (2o, 2o+m, Q̄, Q̄, 2o+m, 2o),
    conserved sum = 10o+4m+2i.

These relations concern the guide with its reflecting ends. A central change alone need not change the conserved sum.

## 1 · Why no arbitrarily late stops are required

For effects spanned by permutations of the six colours, the [character check](test_spectrum_bound.py) separates seven irreducible permutation blocks. This is also the algebra invariant under a common unitary colour rotation by Schur–Weyl duality. Path reversal commutes with both layers. In each block split the two reversal parities. For eigenvalues λ, μ in the block compute the polynomial of 32²(λ/μ+μ/λ) by the [integer power sums](spectrum_bound.py). Opposite parities never give +2·32² within one block. The steady part of every such effect therefore agrees with its mirror, including q₂ and q₃, for arbitrary inputs. Coherence between different blocks may survive for [fixed-letter comparisons](../row_27/steady_frame.md).

Take the least common multiple of square-free parts over like and unlike parities, removing +2·32². The resulting degree-120 polynomial p excludes both endpoints. Clearing content in z¹²⁰ p(32²(z+1/z)) gives **241 positive integers**. Dividing by their sum annihilates every nonconstant phase of D on this algebra and retains the constant. [The receipt](steady_source.json) stores those integers as strings in increasing age order. These weights work for all the specified invariant comparisons.

Shorter lists apply to selected questions. In [the exact test](test_steady_window.py) multiply each trial polynomial by z−1 and substitute D. Horner evaluation in the permutation algebra clears 32 at each step. Sum coefficients giving the same output on each input word, up to common colour renaming. Zero proves stationarity. Normalizing the polynomial at 1 preserves the constant component.

| Question at the chosen age | Largest age in sweeps | Weights |
|---|---:|---|
| One specified central score | 212 | positive |
| Mean Q or any of the three pooled live prices | 106 | signed |
| Mean Q or any of the three pooled live prices | 119 | positive |

For q₂ alone the first 213 iterates are independent. For Q the first 107 are independent. A minor rank computation uses 300 projected coordinates on the 90 words with two of each colour, modulo 65537 with i represented by 256. Independence over this field implies independence over the Gaussian rationals since the denominators are powers of two. Thus any weighting giving a stationary Q for every input is divisible by the degree-106 polynomial. For this shortest signed divisor the normalized absolute coefficient sum exceeds 164, amplifying possible rate errors.

A nonnegative multiple of degree at most 118 could be padded with zeroes and added to its reversal. The result would be a nonzero nonnegative palindromic multiple since the divisor is palindromic. The [rational certificate](steady_window.py) constructs a strictly positive vector orthogonal to the first halves of **all** symmetric degree-118 multiples. This is impossible for a nonzero nonnegative vector. At degree 119 the file gives a strictly positive multiple. Thus 119 is sharp for nonnegative age weights on Q alone, over all inputs, measured from age zero. This proof does not optimize a different instrument, a restricted source family or the number of copies.

## 2a · Does changing a question change the total?

Use the [ordered reference](ordered_reference.md) before A. Its steady (o,m,i) is approximately (.09140126,.24205256,.24205256). Each pair of holders compares two [joint pointer questions](../row_19/shared_pointer.md), with independent trials for subsequent prices and end flags. The receipt lists sum then difference for all fifteen pairs. Divide the pointer, repeat, central and flag entries by 10¹¹. Here the sign is difference minus sum.

| Holders | Initial Q change | Steady Q change | Wall pressure change | Conserved sum change |
|---|---:|---:|---:|---:|
| 291 and 481 | +.03423029 | +.01178410 | +.00491902 | +.06846058 |
| 291 and 483 | 0 | −.02156433 | +.00585007 | 0 |

The latter question leaves each initial triple unchanged since none contains both holders. The later signal redistributes the score. Dephasing the pointer before writing removes both effects. The [opposite initial slopes](opposed_areas.md) +4/9 and −4/9 give **+.13111794 on each side** in the steady comparison. The supplied perturbation has a mirror-even part. A purely mirror-odd change gives zero steady slope.

At this stationary reference the entropy derivative of each fixed triple register is β times its mean score derivative, β = 2 ln(2)/3. This follows by differentiating the normalized ordered probabilities at the reference. The 119-sweep protocol infers each steady slope by reflection of the pooled mean. A single triple measured with those short weights can still carry a transient. Use the 212-sweep list to test its score independently. It does not calibrate arbitrary preparations. The [joint control](six_way.md) separates this entropy slope from the pressure even when every proper subset of the initial reports agrees. A physical boundary, fixed proper volume and common coupling remain to be established.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.steady_source"
.venv/bin/python -B -m "$p.steady_window"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_steady_source" "$p.test_steady_window"
~~~
