# Can a distant pair tell a continuing pulse from a replacement?

**[Can a relay replace a pulse when the appointment is public?](../private_signal/README.md)** Keep the starting side of a transfer private until 52 and 56 commit their readings. A relay that measures the released radiation and makes a replacement can match every average. Even with the arrival time it adds detectable noise. The relay must leave at least 0.007371 excess occupation, against an allowance of 0.00000008. A copy of the initial gradient can reveal the choice. The calibrated receiver and a private source remain essential.

**A single final electric read per trial suffices under the calibrated field law.** 52–56 keeps every outcome of two ordinary openings. It recovers **0.01477598** as the probability per attempt for one quantum in the travelling direction and none elsewhere. A blind relay that measures the incoming radiation and makes a fresh pulse cannot reproduce both adjacent ages. A relay told the age can. The inference uses repeated preparations, a calibrated clock comparison and many detector settings. No owner sends its opening outcome.

[Choices](DESIGN.md) · [Calculation](measure.py) · [Receipt](result.json) · [Checks](test_measure.py)

## Launch

This is a simulated follow-up on the complete Level 1 chart, seed 2026120113 of release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Supply the [field tags](../../row_13/field_tags/README.md) placement with definite colours, balanced stationary gradient and canonical transverse ground. Both service orders force openings 32–70 and 17–19, each with two equally weighted charge locations. No booked exchange, reversal, local herald, colour determinant or joint source measurement enters. 17–19 is a bridge. Its whole write stays there whenever it occurs.

Count n continuing c3 comparisons from the opening at 32–70. Subtract the stationary blank at 52–56. The steady part C is zero or Δ = 0.01289991 with equal weights. The pulse from the moving alternative starts with amplitude a, the [canonical write](../quantum_flight/PROOF.md) of +3 on 32–70. Its transverse field reaches 52–56 with a first difference from silence after four counts. The other alternative leaves the vacuum. The law gives d = Rⁿa with R the diagonal free rotation. For **any** such ordinary opening with a nonzero transverse write and stable canonical modes, s = ‖a‖² is positive, constant under the free step, and the probability of exactly one in d and none elsewhere is s exp(−s)/2 at every age. Here s = 0.03046616. A bridge alone gives zero. This launches a mixture that includes vacuum and higher numbers. The test below checks the entire travelling packet rather than identifying a particle on each trial.

## An unselected test

Allow arbitrary finite-second-moment radiation arriving at the detector window. Assume the same binary steady locations and weights. During that window the calibrated electric reading is

    E(t) = C + Σ F_j R_j^t b_j + adjoint of the sum.

F is the real electric calibration and b are the 26 canonical annihilators. C commutes with them. For each age test

    D = Σ ⟨(b_j − d_j C/Δ)†(b_j − d_j C/Δ)⟩.

This is a statistic, with no physical displacement. In each steady sector it is displaced occupation. Its kernel selects the desired coherent pulse or the blank. The probability of missing that target is at most the occupation, since the next displaced number is one. Trace distance to the corresponding pure target is at most the square root of this probability. Averaging the two sectors gives an absolute error ≤ √D for any radiation probability. Coherences between steady locations are invisible.

**One reading.** Repeat independently at 3,000 extra waits (seed and range in the receipt and code). Square each terminal reading and average at fixed wait. The [frequency design](../charge_release/RECEIVER.md) extended by the 52 signed fundamentals has 1,405 distinct lines including DC. For V = Σ F_j² the constant coefficient and the coefficient of R_j^t are

    M₀ = V + Δ²/2 + 2 Σ F_j² ⟨N_j⟩,      M_j = 2 F_j ⟨C b_j⟩.

Thus the weighted version of D, with each summand multiplied by F_j², equals

    (M₀ − V − Δ²/2 + Σ F_j² |d_j|²)/2 − Re Σ F_j conjugate(d_j) M_j / Δ.

Real linear combinations extract M₀ and this last statistic, with absolute weight sums below 15 and F_j² above 0.00098. The sum of absolute harmonic coefficients is ≤ 53 M₀ by Cauchy on the 53 terms of E(t)†E(t). Assume 10⁻¹¹ absolute error per average and per recovered harmonic response, including phase error in that response, with other calibrations exact. The first extraction below 6.9 implies M₀ < 7 after errors. With 10⁻⁹ allowance for nominal residual the test gives D ≤ (10⁻⁹ + 15·10⁻¹¹ + 53·7·10⁻¹¹)/0.00098 < **0.0000051**. Each row of `single.rows` gives age, score and three controls. A static shift, one extra count and half power return 0.00367818, 0.00287375 and 0.00031554, against nominal zero.

**Shorter windows.** Use [two immediate independent meters](../local_copies/README.md#two-independent-meters) to recover the uncentred symmetric products M at 53 times, using first reads for the diagonal. With u all ones, A_tj = F_j R_j^t, G = Re AA†, B = (G + uuᵀ)⁻¹, w = Bu, P = B − wwᵀ, one has wᵀE = C. This follows by inverting the real square frame [u, Re A, −Im A]. P sums squares of the 52 transverse quadratures. With h twice the unselected launch mean trace, the predicted dynamic trace y = Re(A Rⁿ A†) P h. The replay obtains h separately by seam and face recurrence. Hence

    T = I − y wᵀ/Δ,           D = (tr[Tᵀ P T M] − 52)/4.

The total absolute weight before division is below 30,000. At 10⁻¹¹ per corrected product, exact pilot and detector calibration and 10⁻⁹ nominal allowance, D < **8·10⁻⁸**. This gives **0.01449314 to 0.01505883** for exactly one. These are conditional resolution budgets on calculated expectations. No finite shot count or instrument achieving them is inferred. The receipt gives means in units of 10⁻¹² and controls including a reversed and a stopped pulse. A rotation with the same spectrum, conjugated by reflection of the component of R²a perpendicular to a and Ra, passes ages 0 and 1 but scores 0.00007035 at 2 and 0.01308555 at 13. All interventions precede the calibrated window.

## Blind replacement and an ideal limit

Compare two equally frequent inputs of age 0 or 1 to one common channel, with desired output ages n or n+1. The relay may know the steady location. It receives only the radiation there, without the age, timing clues or correlated memory. Let c = exp(−‖(R−I)a‖²/2) = 0.98992160. If the input tests give D ≤ ε, the moving inputs differ in trace distance by at most √(1−c²) + 2√(2ε). Any measurement therefore leaves at least one minus this distance as common outcome mass. For each such outcome any newly prepared output has summed failure against the two desired projectors at least 1−c, by their largest summed eigenvalue. Averaging ages and including the moving half, the mean output D is at least

    (1−c)(1−√(1−c²)−2√(2ε))/4.

This exceeds **0.00214668** even at the single-read budget. A fixed coherent midpoint gives 0.00253238. This excludes a class of replacements under an explicit information restriction. The controls do not establish secrecy, and a timed source could mimic every reading.

There is a stronger exact implication. Suppose one common radiation channel in the moving sector sends **all** incoming ages m to the pure targets of age m+n. In an isometric dilation, each pure output factors from the environment. All coherent inner products are nonzero and unchanged, so every environmental vector agrees. Hence free evolution is forced on the closed span of those inputs.

On this chart that span is the entire radiation Fock space. The [separate sign flips](../../row_13/radiation_exchange/PROOF.md) of the 26 energies e_j fix every k_j because ℚ(e_j²) ⊂ ℚ(k_j) and both degrees are 26. Extend the real splitting-field flips fixing i. Each inverts only one R_j = 1−k_j/18−i e_j/6. No R_j has finite order by the [norm argument](../joint_birth/PROOF.md), since all conjugates of 2−R_j−1/R_j lie strictly between zero and one. Applying each flip to a multiplicative relation proves independence. Thus different occupation words have distinct phases. Every coefficient is nonzero by [nonbridge coverage](../local_flight/README.md). Cesàro averaging the incident orbit against any chosen word's phase isolates that word by dominated convergence. Finite age tests do not imply this ideal premise or a uniform channel bound.

This advances the radiation comparison on the declared quantization, ground preparation, service and clock rules. It neither generates the balanced initial source nor tests free motion of a material single. Detector calibration and the finite chart remain supplied. No change of grade follows here.

From the repository root with `PYTHONPATH=.` run

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.ordinary_signal.measure --archive
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_04/ordinary_signal

Omit `--archive` for the pinned local chart.
