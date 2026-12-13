# Which part of the answer survives a split?

**After a rare two-fragment detection, the observers can recover the initial neutral or positive label with 81.91% worst-case accuracy if they retain both fragments coherently.** The right fragment alone gives about 56.63%, the left about 50.79%. An error-free answer with an option to abstain needs information from both sides. A two-bit message from the left and a coherent measurement on the right suffice.

[Calculation](branch_readout.py) · [Rounded amplitudes and detector settings](branch_readout.json) · [Integer checks](test_branch_readout.py) · [All-launch address comparison](identity.md) · [Breakup preparation and probabilities](escape.md)

## What the observers have to preserve

Use the [twelve holders, six columns and four matchings](escape.md#one-launch-and-one-release) of release `20261203-electric-seams-v1`, Level 202, radius 7,904. Manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are calculated follow-ups using the enrolled addresses and priorities. The initial nine is neutral for N and positive for P. A mobile tenth member makes their complete stocks equal. Hide the class and allow any complex amplitudes or mixture over its three minority locations. Count twenty continuing records on each holder from release, including waits. Make no earlier measurements.

Require one yes/no flag for the [complete separation event](escape.md#the-price-that-the-observers-can-certify), retaining no additional record. Holders 1557804864 and 1557804352 are vacant. The squared cut sum is 12, and each remaining side passes its three-colour determinant. The left team spans 1557806156 through 1557804672 and the right 1557806464 through 1557806862. Each has four possibilities in path order.

    CCLCU, CLCCU, UCCLC, UCLCC

Each alternative includes its own local electric writes. Both sides return to zero at the gap. In this sector the internal writes and colour determinant therefore permit a left and right factorization. Both sides are neutral for both launches. The observers can read which class was prepared only from other differences. A record of the individual occupancy or interior cut values could destroy coherence. Access to the full local alternatives, including their writes and relative phases, is an apparatus assumption.

Use the count-20 block X = [A B] of [the separation receipt](escape.json), row order left then right. For N the success vector of a unit input x is Ax. Its squared norm is the flag probability and its normalization gives the conditional amplitudes. Use B for P. Across the two classes the flag rates per **million original attempts** span 50.731–319.674 for N and 74.496–482.613 for P. These intervals overlap. No sign of binding or identification of a surviving particle follows from decoding the source label.

## If the observers must give an answer

Compare the best attainable lower bound on the probability of a correct answer **conditional on the flag**, requiring the same guarantee for each class and every minority input. No class prior is assumed. Single-side teams get the shared flag and their own fragment only. The copy control keeps both pattern names but has lost their relative phases.

| Available on a pass | Guaranteed accuracy | Upper bound on best guarantee |
|---|---:|---:|
| Left only | 50.78% | 50.80% |
| Right only | 56.62% | 56.64% |
| Both sharp words | 51.77% | 51.79% |
| Both coherently | 81.91% | 81.92% |

For the last line let c be the largest absolute overlap between unit vectors in the ranges of A and B. The bank gives .76983 < c < .76984. Take orthonormal frames in each range and diagonalize their overlap by a singular value decomposition. The matching vector pairs now span mutually orthogonal planes. In each plane the difference of the two unit projectors has eigenvalues ±√(1−cᵢ²) for that pair's overlap cᵢ. Read its sign, positive for N. Each of the two vectors answers correctly with probability (1+√(1−cᵢ²))/2. The result for any superposition is a weighted average over planes. Conversely no test on the closest pair can exceed this average for equal probabilities, since the positive part of their projector difference already maximizes the contrast. The exact optimum is (1+√(1−c²))/2.

The [checks](test_branch_readout.py) bound c using the Gram matrix G = X†X. Let D contain just its two diagonal blocks. By normalizing the blocks, γD + G − D is positive definite exactly when γ > c. The two rational endpoints bracket that boundary.

## Allow an inconclusive answer

**Both coherent, conditional guarantee.** Within the span of A and B use the projector perpendicular to B to certify N, and vice versa, dividing both effects by 1+c. Their sum is at most the identity by the same plane decomposition. Each class succeeds with probability at least (1−c²)/(1+c) = 1−c, about **23.016% of passes**. This is optimal. For the closest pair, the overlap c must come entirely from the inconclusive effect because neither successful effect can respond to the wrong label. Cauchy–Schwarz bounds c by the geometric mean of the two inconclusive probabilities.

**Both coherent, unconditional guarantee.** Now count a failure to split as inconclusive. The largest uniform probability of a conclusive and correct answer on the split branch is exactly the least eigenvalue of G, between **37.34 and 37.35 per million attempts**. For any error-free effects, pulling their sum back through X gives a block diagonal matrix. Each diagonal block must dominate the claimed probability times the identity. The whole pullback is at most G, proving the ceiling. The [inverse filter](escape.md#how-36-binary-frequencies-suffice) attains it by restoring the input and then reading its class. These two optimizations use different detectors.

**One message, local measurements.** The left team reads its pattern and sends the row number. The right team keeps the corresponding four alternatives coherent. Flip a fair coin to choose which label to certify. Against the rival's 4 by 3 row block, measure the unit direction orthogonal to its three columns. Announce the chosen class only on a hit. The checker constructs these four directions for each rival from signed minors, verifies zero overlap, then sums the four pulled-back hit effects with weight one half. This gives at least **3.8 per million original attempts** for either class, and over 1.4% conditional success. This is one construction without an optimality claim.

**One side erased, or both copied.** Mix each class's three launch columns equally. After the flag and either erasure the normalized local matrix for each class exceeds .01 I. After copying both, every one of the sixteen pattern probabilities exceeds .01 in each mixture. Thus any nonzero conclusive effect would sometimes report the wrong class on some input. The uniform error-free rate is exactly zero. Erasing a fragment is different from sending its word.

## Checking the local estimates

For a reduced detector the receipt supplies a Hermitian H with −I ≤ H ≤ I. Use (I+H)/2 to answer N. For a side read four diagonal coefficients followed by real and imaginary parts above the diagonal in lexicographic order. For a copy read the sixteen diagonal values. Divide by 10,000. Lift H by the untouched identity when needed. Compress each class's correct effect through A or B and subtract the claimed lower bound times that class's Gram matrix. Positive leading minors establish the guarantee.

For a ceiling use the two supplied input factors T from `mixtures`. Form AT_N and BT_P. Multiply each by its own adjoint, apply the erasure or diagonal copy and divide both by the sum of their traces. These are possible conditional ensembles with class weights included. Write Δ for their difference. No binary reader can beat (1+‖Δ‖₁)/2 on this weighted average, by choosing the sign of Δ. The worst input cannot do better. For a local reader the verifier checks that `cap` divided by 10⁷ dominates both Δ and −Δ, so its trace bounds the trace norm. The diagonal case is a sum of absolute values. Optimization only proposes the apparatus and adverse inputs. The checker uses integer arithmetic on the rounded bank without assuming optimizer convergence.

The absolute amplitudes are rounded to 10⁻¹⁰ in each component. These coherences require a calibrated fragment comparison, such as the [reference-arm protocol](memory.md#compare-amplitudes-at-the-holders). Binary flag probabilities alone cannot recover the local bases. For a total operator error δ in X with δ < .0061, every normalized successful vector changes in norm by at most 2δ/.0061, using the lower bound on G. This also bounds changes in the conditional accuracy of any fixed reader. An ideal forbidden click can gain probability up to δ² per original attempt for a fixed error-free detector. Rounding alone contributes less than 7 × 10⁻¹⁰ to δ. There is no certified propagation or apparatus error here. Exact zero error is a statement about ideal amplitudes and effects.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$m.branch_readout" --mounted
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_branch_readout"
~~~

Omit `--mounted` to use the deposited route. Normal replay reuses the supplied detector coefficients and adverse inputs. The function `read(redesign=True)` proposes a new set.
