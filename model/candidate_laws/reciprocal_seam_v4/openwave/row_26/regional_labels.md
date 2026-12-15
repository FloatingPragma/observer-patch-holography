# What the four ordered scores alone can rule out

**The largest feasible Gibbs slope for the score histogram lies between 1.220591 and 1.220592.** The point-energy comparison in [regional scale](regional_scale.md) requires at least π²/8 ≈ 1.23370. Even losing every separate pair reading leaves a test that rejects that calibration. The regional slope π²/20 passes.

[Calculation](regional_labels.py) · [Independent triple and resolution checks](test_regional_labels.py) · [Ordered reference](ordered_reference.md)

Here the four frequencies test a necessary condition on a thermal 27-label reference. Entropy is still evaluated on individually resolved labels. If one computed Shannon entropy on the four groups alone, the derivative at that reference would acquire the additional term −Σ log(multiplicity) δfrequency. The exclusion concerns the stated Gibbs comparison.

## 2a · Which probabilities enter?

Use the Level 4 follow-up on 288–291–290–481–483–480, numbered 0–5, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the equal-charge preparation, fixed exterior and the supplied [ordered triple instrument](exterior_balance.md). The holders count continuing records including waits. On fresh copies read 291–290–481 just before B. The preparation repeats after each AB cycle, or the copies use the [241 weighted ages](steady_source.md) measured in complete sweeps before A, followed by A. Keep every outcome.

Write k = √3/2. Group the 27 labels by ordered score q, with frequencies

    score      0       3/2−k      3/2+k      3
    labels    10           8          8      1
    fraction   s           l          h      a.

The Gibbs prediction assigns each label weight exp(−βq)/Z. Test the four fractions by forming

    M = l+h,     C = 3M/2+3a,     D = k(h−l).

Here C is the sum of the three pair odds and D the ordered correction. To see why the histogram fixes both, write P for the odd projector, T for the native turn. Immediately before B the score is q = P₂₃ + 2 T₂₃† P₁₂ T₂₃. The sum of the three P's has values 0, 3/2, 3 on the symmetric, mixed and alternating triple sectors. Subtract this sum from q. The result vanishes outside the mixed sector, squares to 3/4 on it and has trace zero. The test checks these identities on the 27 colours with dyadic arithmetic. The three individual pair odds can still differ at the same histogram.

## A preparation at 1.220591

Use the [mode construction](ordered_reference.md) with B next. Take the following simple modes of Re F + 2 Im F for B followed by A. The last column is rounded.

| Word | Root near | Weight |
|---|---:|---:|
| 000012 | −.17431 | .461776279 |
| 000001 | .46825 | .532781873 |
| 001122 | 2 exactly | .005441674 |
| Uniform | all words | .000000173 |

Choose the exact weights by solving for C,D,a and normalization at the stated slope. Interval arithmetic proves the system invertible and each weight above 10⁻⁷. Sweep stationarity, reflection and the conjugation between stops follow for each simple mode as in the ordered construction. Both central triples give these four frequencies at both stops with the appropriate active roles.

For all 27 individual probabilities, use the same 186 common colour settings as in that construction. Each score eigenspace carries a single irreducible colour representation, so averaging equalizes the probabilities inside each eigenspace. Coherences between the two equivalent mixed sectors can survive. Indeed the odds on 13 and 12 differ by **more than .13** before B. This preparation passes a label test and fails the stronger full-marginal test.

## Why 1.220592 and above are impossible

Every stationary comparison obeys both inequalities W = cC + D + g a + b ≥ 0 with the following exact decimals.

| c | g | b |
|---:|---:|---:|
| .4524358518 | −2.7227246970 | .0027031957 |
| .463 | −1.389 | 0 |

The [integer positivity check](regional_scale.py) pulls the corresponding operators back through A and averages over the full 241 ages. All seven permutation types on six three-colour holders occur in the 90 arrangements of 001122. The first averaged effect is positive definite there. For the second the symmetric line is zero and is tested separately. After integer congruence the remaining positivity follows by strict diagonal dominance. This proves both bounds for any preparation under that averaging, including coherent mixtures. Omitting the averaging on an arbitrary launch can fail both bounds. A terminal triple prepared in the lower mixed eigenspace gives W = 3c/2−k+b < 0 in each test.

For a Gibbs histogram let u = exp(−3β/2). Multiplying the first W by Z/u gives

    (24c+16b) cosh(kβ) − 16k sinh(kβ) + (3c+g+b)u + 10b/u.

At β=1.220592 the original W is below −10⁻⁸. Through β=1.28 the derivative of the displayed expression is below −5, bounding each term at the more conservative endpoint. For β≥1.28 the second W divided by M is .6945−k tanh(kβ), below −.0013 and decreasing. These comparisons cover all finite slopes in the excluded interval.

At π²/8 the first deficit exceeds .00099. Absolute errors ε on l,h and a cost at most 3.10ε on W. Errors below .0003 therefore separate this fixed prediction from every exact stationary histogram. This error budget assumes the specified preparation timing and calibrated detector.

## 2b · Scope

The exclusion applies to the [point-energy assignment](regional_scale.md) with its prescribed centre, kernel and normalization. The mixture is supplied. Neither the selection of a physical reference nor a conversion of this score to proper stress, length or area follows from the histogram.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.regional_labels"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_regional_labels"
~~~
