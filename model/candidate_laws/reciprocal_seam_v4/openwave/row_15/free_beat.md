# A relative price test with both preparations free

**After one sweep the neutral and positive launches give a relative signal of definite sign for every matched minority preparation.** Changing one preparation phase while leaving its sharp launch probabilities alone can reverse the sign. Over longer delays there is no dominant frequency difference between the two complete launches, or between either one and the separated comparison. Less than 5.7% of the relative spectral weight can lie in any interval of width .02 radians per sweep.

[Binary frequencies](free_beat.json) · [Calculation](free_beat.py) · [Checks](test_free_beat.py) · [Held comparison](calibrated.md) · [Earlier spread test](../row_13/spread.md)

## One guide, two choices of preparation

Use the [signed ten on twelve holders](../row_13/escape.md#one-launch-and-one-release) from 1557806156 to 1557806862. Release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the geometry and priorities. These are simulated follow-ups. Keep the exterior fixed, faces parked and all eleven guide contacts enrolled. Four continuing counts including waits form one sweep U. Both alternatives evolve on the same free schedule. There is no hold, location mark, monitor or change of receiver with age.

Take the following orthogonal columns in order. Each includes its electric writes.

* N and P, three columns each for the A, B and C placements of the minority weak member. The letters denote the neutral and positive **initial nines**. Each comes with its own mobile companion. Both end holders start vacant.
* The [sixteen minimum-price split reports](../row_13/herald.md) used here as fresh preparations. Place vacancies at 1557804864 and 1557804352. On each side use a three-colour determinant and one of CCLCU, CLCCU, UCCLC, UCLCC. The left index varies slowly. Denote the first combination by S.

The split reports have minimum fourth-matching price at release. The first subsequent matching changes that comparison and the fragments can meet. These are separated controls, with no independently established energy of escape. All 22 columns have the same inventory. Scalar prices per stock, or an unknown phase common to a sweep, cancel below.

## What the holders measure

On fresh copies choose an orthogonal pair a,b from the list. Prepare (a + z b)/√2. After j sweeps test for (a + w b)/√2. Use z and w independently in order 1, i, −1, −i. Let p(w,z) be the yes rate per attempt. Then

    mⱼ = Σ₍w,z₎ conjugate(w) z p(w,z) / 4
       = ⟨a,Uʲa⟩ conjugate(⟨b,Uʲb⟩).

Indeed the numerator in the amplitude is the sum of four terms with phase factors 1, z, conjugate(w), z conjugate(w). The probability divides its squared modulus by four. The sum extracts exactly the interference of the fourth term with the first in the indicated order. Crossings between a and b are allowed. Copying which alternative was launched removes the z dependence and gives zero. Coherent preparation and terminal projections with the stated phase calibration are supplied.

For a single frequency difference Δ the answer would be exp(−ijΔ). Even allowing variable positive contrast would still require arg mⱼ = j arg m₁ modulo whole turns.

| Free comparison | Sweeps | Real part | Imaginary part | Arg mⱼ |
|---|---:|---:|---:|---:|
| N_A with P_A | 1 | .02572869 | .00063854 | .024813 |
| N_A with P_A | 3 | −.00000275 | .00006901 | 1.610581 |
| N_A with S | 1 | −.00318077 | .00950255 | 1.893802 |
| N_A with S | 2 | .00005412 | .00006547 | .880059 |

The circular discrepancies exceed 1.53 and 2.90 radians respectively. At absolute error 10⁻⁶ per port, the error in mⱼ is at most 4 × 10⁻⁶. Adding the error disk angles asin(4 × 10⁻⁶/|mⱼ|), with weight j on the first angle, costs less than .06 radians in each discrepancy. These are comparisons of complete returns. Their arguments do not price either isolated nine.

## The sign on all matched preparations

Let A and B be the three-by-three return matrices on N and P at one sweep. For an arbitrary matched unit vector x of minority amplitudes the reading is

    m₁ = (x†Ax) conjugate(x†Bx).

Use Nⱼ and Pₗ at launch and Nᵢ and Pₖ at the detector. The same phase sum gives Aᵢⱼ conjugate(Bₖₗ). Thus the 81 panels in `matched` determine K = A ⊗ B† with row (i,l) and column (j,k). Let H = (K−K†)/(2i) and let T exchange the two minority indices. The [integer check](test_free_beat.py) gives

    (H + THT)/2 > .00063 I.

Since x ⊗ x is symmetric, **Im m₁ exceeds .00063 for every common x**. Mixtures of matched choices inherit the bound. Even averaging over independent draws of x and y from the same ensemble ρ gives the same inequality for Im[tr(Aρ) conjugate(tr(Bρ))], because ρ ⊗ ρ commutes with T. This latter protocol draws the vectors before making the coherent two-arm preparation. With 10⁻⁵ error per probability, the operator error is at most 9 × 4 × 10⁻⁵, leaving the sign resolved.

Matching the three placement probabilities alone is insufficient. Take (3,−1,0)/√10 on N and (3,1,0)/√10 on P. The imaginary part is **−.00134414**. The relative preparation phases matter even though the reported placement frequencies are identical. A positive imaginary part would correspond to a *negative* first-minus-second price on the principal branch for a pure line.

## How much of the signal can be stationary?

Let V insert the 22 columns into the guide. At each stop ask whether the output returns anywhere to that span, including either starting geometry. On input x the probability is x†Cⱼx with

    Lⱼ = V†UʲV,       Cⱼ = Lⱼ† Lⱼ.

For j = 1 use each column and each equal normalized pair with relative phase 1 or i. Subtract the mean of the two individual rates from the first pair rate to recover the real part. Reverse the subtraction on the second to recover the imaginary part. Integer leading minors give C₁ < .0423 I. An absolute error ε = 10⁻⁵ per probability including rounding costs at most (1 + 42√2)ε in operator norm. Take b₁ = .04291 using √2 < 10/7. For j = 2 through 20 only the 22 individual rates are needed. Use their sum plus 22ε as bⱼ. These 902 binary means imply ‖Lⱼ‖² ≤ bⱼ by positivity and the trace bound.

Write the sweep eigenvalues as exp(−iθ). For two preparations let μ be the distribution of their phase differences θ₁−θ₂ modulo 2π. For a product input the moments are exactly the mⱼ above. More generally, allow any correlated input supported on V ⊗ V. The moment operator is Lⱼ ⊗ Lⱼ†, since the second factor enters conjugated in the phase comparison. Its norm is at most bⱼ. No physical backwards sweep is required. The same two-phase comparisons recover matrix elements between disjoint launch families. For arbitrary overlapping families the bound follows directly from the separate return tests. For every phase origin α the moments of δ = θ₁−θ₂−α therefore have modulus at most bⱼ.

* **Every closed arc of width .02 radians carries less than 5.7%.** This includes all coincident lines and allows the centre to be chosen after taking the readings.
* **Every open semicircle contains more than 40%.** A polynomial below the indicator gives the bound proved below. There is substantial weight on either side of any proposed phase origin.
* **Every arc of width .4 radians contains more than 1.7% and less than 14%.** For the lower bound use (1000 cos δ − 981)|Σₖ aₖ exp(ikδ)|² with coefficients 15, 29, 43, 56, 68, 78, 87, 93, 97, 100 followed by their reverse. It is nonpositive outside the open arc since cos(.2) < .981. Inside, it is at most 19(Σ aₖ)². For its Fourier coefficients cⱼ the lower bound c₀ − 2 Σⱼ₌₁…₂₀ |cⱼ| bⱼ exceeds .017 times this maximum by integer and rational arithmetic.
* **Unwrapped energy.** If U = exp(−4iK) for a time-independent price K per matched count, take α = 4e for any proposed difference e. A real unwrapped difference has squared error at least δ²/16 using the principal δ. The Fourier series δ² = π²/3 + 4 Σⱼ≥₁ (−1)ʲ cos(jδ)/j² follows by integrating twice for the coefficients. Its mean is at least π²/3 − 4 Σⱼ₌₁…₂₀ bⱼ/j² − 4/20 by the tail integral. Hence the rms error exceeds .425 radians per count on every branch choice.

### Finite resolution and energy separation

Centre an arc at α and let Dₙ = Σₖ exp(ikδ), summing n consecutive integers symmetrically about zero. The mean of |Dₙ|² is at most n + 2 Σⱼ₌₁…ₙ₋₁ (n−j)bⱼ. On |δ| ≤ r use cos u ≥ 1−u²/2. For n = 21 and r = .01 this gives D₂₁ ≥ 20.9615 and the mean square is below 24.943. Their ratio after squaring the lower bound gives the 5.7% limit. With n = 11 and r = .2 one already gets below 16.3%.

For the sharper 14% limit take D = Σₖ₌₋₁₀…₁₀ a₍|k|₎ exp(ikδ) with weights (4,4,4,3,3,2,1,1,0,−1,−2). For positive weights bound the cosine below by its Taylor polynomial through degree six, and for negative weights above through degree eight. The alternating tails decrease for |kδ| ≤ 2. This gives a lower polynomial in t = (5δ)², concave on [0,1] with both endpoints above 33.68. For the coefficients cⱼ of |D|², the [rational check](test_free_beat.py) gives c₀ + 2 Σⱼ₌₁…₂₀ |cⱼ| bⱼ < .14 × 33.68².

For a price K as above, **any signed difference window of full width .02 radians per count has less than 6% weight**. Four counts per sweep give r = .04. The cosine terms of D₂₁ are smallest at the endpoint. Taylor through degree six gives D₂₁ > 20.38938 there. The same test checks the ratio with all probability errors included. This bound includes every alias together. Taking the union of windows centred at any e and −e gives less than 12% for an unsigned separation at that resolution. It also bounds any two chosen signed windows, regardless of their spacing. The mapping to an unwrapped energy uses the assumed generator. The arc bounds themselves use only the repeated sweep.

### Why the half-circle estimate holds

Interpolate the indicator of x > 0 at the eleven distinct points cos(kπ/10), k = 0,…,10, by a polynomial P of degree at most 18. Also require zero derivative at the eight interior points other than zero. These nineteen conditions determine P by ordinary repeated-node interpolation. Its derivative has eight prescribed zeros and by Rolle's theorem one in each of the nine intervals whose endpoint values agree. These are all its roots and all are simple. The derivative is positive in the sole rising interval immediately right of zero. Following the sign changes on each side, the graph dips below the common endpoint height on every constant-endpoint interval. Thus P(x) ≤ 1[x>0] on [−1,1].

The constant Fourier coefficient of P(cos δ) equals its average on the twenty equally spaced angles, since its degree is below twenty. Exactly nine samples are positive, giving 9/20. The mean absolute difference from the indicator is therefore 1/20. Each nonconstant coefficient has magnitude at most 1/20 plus 1/(πj) for odd j, or just 1/20 for even j, by direct integration of the indicator. Substituting these bounds through j = 18 and π > 3 gives a lower probability above .40.

## Scope and replay

This excludes a dominant rest beat of the complete stated preparations. A stable internal component with a momentum distribution, motion of the companion, or a smaller line could still contribute. The measurements do not tag three constituents through a collision, certify a conserved breakup energy, or assign a separate absolute price to either nine. The numerical error budgets describe required accuracy, with no claim of attained sampling or propagation precision.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.free_beat" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_free_beat"
~~~

Omit `--mounted` to use the deposited path.
