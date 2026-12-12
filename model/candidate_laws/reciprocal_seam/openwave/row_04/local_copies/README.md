# Can one distant pair check the two-copy result?

**[Can one local kick test how a charge signal travels?](../local_input/README.md)** At 52–56 one electric kick per illuminated trial tests whether radiation travels differently for two charge locations. A change invisible on empty input is detected even when all frequencies stay fixed. A delayed check reveals when a change disappears after thirteen records. The test needs calibrated contacts and a trusted reversal. The ordinary response shows no relative rotation.

**Yes, with repeated local readings and the source reports.** At 52–56 each trial uses at most two ordinary electric meters, read and discarded individually. There is no mixing of beams, storage of an earlier signal, photon counter or long-lived receiver memory. The receiver checks all 26 moving directions, including those the original source leaves empty.

The reconstructed probability of exactly one quantum per attempt is **0.02053839 ± 0.00008**. The purity of that component together with the private source records is at least **0.98425**. A signal frozen at release fails the age comparison after one count. Adding an extra quantum outside every emitted direction fails even though all the mean readings and source reports agree.

[Design](DESIGN.md) · [Reports](result.json) · [Reconstruction](read.py) · [Independent checks](test_read.py)

## Records

Keep the [three-source preparation](../selection_free/README.md), including every flag, on release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the chart and orientations of 1–3, 10–11 and 25–66. These are simulated follow-ups. Nine colours on the first available holders balance the three doubles. The receiver needs no list of these holders. It subtracts its stationary reading on matched blanks.

After one strict opening interval, the [corrected reset](../capture/PROOF.md#all-locally-corrected-flags) gives one bit at each source. On fresh trials measure the three bits separately in every local X,Y,Z combination **at release**. This gives the 64 Pauli products including identity, in lexicographic I,X,Y,Z order. Summing each product times its matrix and dividing by eight recovers the source matrix S. Use Z reports to sort the later electric records by word w. No later reading selects an earlier success. Assume independent identical preparations, no change of the signal triggered by the choice of source setting, and no subsequent interaction with the source bits. Equivalently one can defer those reads. The inferred entanglement is for the joint comparison before irreversible pointer reads.

The receiver waits n continuing comparisons from reset under c3 and c6. Use the eight earlier appointments through 262144 and one beyond. On each trial choose one or two of the [52 existing times](../local_flight/README.md#why-one-seam-suffices) within the next 1019 comparisons. This reads the field at the **start** of the window under a calibrated detector evolution. No assumption about the preceding n rotations enters the inversion. A stop control withholds those n rotations only.

## Two independent meters

Write E_s for the receiver's electric observable with steady part removed. Write G+iJ for the vacuum correlations ⟨E_s E_t⟩. Each fresh meter has [Q,P]=i, centred noise, variances 1 and 1/4 and zero symmetrised cross moment. Couple by exp(−i E_s P), read Q immediately, retain only its number. At s<t the two readouts in the input coordinates are

    Q₁ + E_s,      Q₂ + E_t + 2 J_ts P₁.

Indeed [E_t,E_s]=2iJ_ts is scalar. Thus the real product expectation is ⟨{E_s,E_t}/2⟩. The imaginary part of ⟨E_s E_t⟩ cancels the Q₁P₁ term. The second variance acquires J_ts² from the disturbance, so use **first** meter variances minus one for all diagonals. The receipt's first pair gives both means, both variances and the raw product for word 111 at times 0 and 28 at release. Separate vacuum copies give G by the same rule. A unit kick exp(−i E_s) shifts the later vacuum mean by 2 J_ts.

For each age and every word measure the real mean column h and centred symmetric covariance M. All 72 covariance banks here equal G at displayed resolution. The replay computes h by direct seam and face evolution on three basis impulses and linear addition. An independent 32-digit check uses K = C A⁻¹ Cᵀ and the second-order recurrence starting with E₋₁ = 0, E₀ = −K times the write divided by nine. On eigenvalue k the response at t multiplies E₀ by sin((t+1)θ)/sin θ for cos θ = 1−k/18. This checks the 10⁻¹² tolerance on every printed-precision mean through age 262145 plus the full window. A sharp write from vacuum is a translation, hence every conditional input has the same vacuum fluctuations. This justifies the common covariance in the forward simulation. **The inference tests that covariance.** It rejects a hidden extra quantum instead of assuming the signal occupies the source span.

## Why those moments suffice

In the declared canonical calibration write E_s = a(v_s)+a†(v_s), with a antilinear. The vectors satisfy ⟨v_s,v_t⟩ = G_st+iJ_st. The 52 real directions span the 26 complex modes by the [single-seam rank proof](../local_flight/README.md#why-one-seam-suffices) and the measured positive minimum eigenvalue 0.002387712. A smaller fixed menu fails for full linear coverage. An invisible real displacement perpendicular to the remaining directions preserves all their statistics. Nothing here bounds a hypothetical mode outside the registered 26.

For each record set l = G⁻¹h/2 and d = Σ l_s v_s. Complex inner products across any two words or ages are lᵀ(G+iJ)l′. Whiten the quadratures by G⁻¹ᐟ². Any real orthonormal frame gives the same sum of squares. In real and imaginary pairs it is 4N+52, by the oscillator commutator. Hence the conditional mean occupation relative to d is

    ⟨N_d⟩ = tr[G⁻¹(M−G)]/4.

This applies to arbitrary inputs with finite second moments. With a different centring d, add the outer product of the mean mismatch to M. Zero implies the unique displaced vacuum. A positive bound also bounds the probability outside that direction because the first nonzero displaced number is one. Crucially this identity tests **every** moving line. The added orthogonal photon in the replay gives exactly one here.

For zero excess, positivity confines the joint report to the span of |w⟩|d_w⟩. Its coefficient matrix R obeys S_uv = R_uv ⟨d_v|d_u⟩ with coherent kets. This recovers arbitrary mixed pointer coherences since every coherent overlap is nonzero. The block with one quantum and none elsewhere therefore has entries

    X_uv = S_uv exp(−⟨d_v,d_u⟩) |d_u)(d_v|,

where round brackets denote ordinary one-particle vectors. The exponential removes the coherent overlap and retains the single-number normalization. The [earlier signs](../selection_free/README.md#preparation-and-comparison) are tr X, tr(X_a X_b) and tr(x_a x_b) with x the source trace. The receipt lists those three in order for equal ages, ages 0 and n, and equal ages with an irreversible source mark. Its first crossed entry is the yield at age zero. Neither the prediction for a line clock nor a fitted source phase enters these contractions.

## Resolution

These are conditional tolerances on moments, including calibration and numerical error. They are demanding. No sample bank at that precision has been collected.

* Take entry error ε = 10⁻¹² on G,J,M,h, and 10⁻⁶ on S. For the reported zero covariance differences, the inverse of the reported G has operator norm below 450 and entrywise absolute sum below 19000. Perturbing G by norm 52ε changes the inverse by at most 450²·52ε/(1−450·52ε), keeping the true sum below 19001. Define physical d using **reported** l with true v. Since ‖l‖₁ < 40, its mean mismatch per entry is at most 81ε. Thus the joint probability δ outside the word-dependent coherent span is bounded by 19001(2ε+(81ε)²)/4 < 10⁻⁸.
* Let P project on that span. For arbitrary joint input ρ the trace norm of ρ−PρP is at most 2√δ by purification and contraction. The compressed coefficient matrix therefore differs from the recovered one in Frobenius norm by at most (2√δ+8·10⁻⁶)/0.90. Indeed tracing out radiation contracts the trace norm and each coherent overlap has magnitude above 0.90, since all squared norms are below 0.051. In the one-quantum block this costs at most √8·0.051 times that error in trace norm by rank and the norms of the one-particle columns.
* The discarded diagonal block costs at most δ in trace norm and the two off-diagonal blocks together at most 2√(0.051δ) by Cauchy applied to a purification after one-quantum projection. Call the sum of these and the preceding rank-eight cost D. Each sign product costs at most (2·0.02054+D)D since both reconstructed yields are below 0.02054 and the true block is positive. The same estimate holds after tracing out pointers. To see this without assuming positivity of the estimated block, expand about the estimate and bound its operator norm by its Frobenius norm, the square root of the corresponding matched sign.
* Finally true and reported complex Gram entries differ by at most 2·40²ε. With |S_uv| < 0.13 and Gram moduli below 0.051, each exponential coefficient changes by less than 5·10⁻¹⁰. Expanding the eight yield terms and 64 products with these bounds costs less than 10⁻⁸ on each reading including final rounding. Total errors are below 0.00008 on yield and 0.0000034 on either sign.

## What the controls separate

At equal ages the joint and radiation signs are 0.000421825656 and 0.000206852829. Their difference exceeds 0.00020817 after errors and excludes separable inputs by the [product-overlap inequality](../selection_free/README.md#preparation-and-comparison). Erasing coherence gives 0.000070441596 on the joint sign while every conditional electric report survives. At ages 0 and 1 the joint sign falls to 0.000408902090, separating the frozen alternative by over 0.00000612 after errors. At ages 0 and 262145 it is 0.000005931064. A common sign reversal invisible to every overlap reverses the measured electric means. The illustrative slot 554 was selected for display by largest absolute release mean and never used to select trials.

This is persistence of the identified radiative component, with a low per-attempt yield. The all-waits extension uses the [independent recurrence](../selection_free/README.md#why-the-result-survives-changes-in-the-preparation). The local reconstruction removes the collective apparatus. It retains the prepared source, reset, isolated free interval, calibrated electric probes, canonical vacuum and completeness of the chart. An identical replacement cannot be resolved. This does not settle [independence of the underlying choices](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#row-4), material binding or a full mark.

From the research root, omit `--archive` without the mounted release.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.local_copies
.venv/bin/python -B -W error -m "$m.read" --archive
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_read"
~~~
