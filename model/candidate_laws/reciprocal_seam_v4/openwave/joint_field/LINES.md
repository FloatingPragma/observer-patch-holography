# Which field frequencies reach both motion links and observer 0?

**All 26 nonzero modes of the inherited Level 1 field are visible on all three seams at exact resolution.** A single signed preparation and three traces predict 26 readings on a different launch. The same calibration predicts the response to a held charge transfer. The short inverse is extremely sensitive to measurement error. With frequencies calibrated separately, 512 records suffice for a bounded-error transfer test.

[Mode register and predictions](lines.json) · [Exact replay](lines.py) · [One-count receiver](../../research/observer_clock/RECEIVER.md) · [Level 3 bridge control](../../research/observer_clock/VISITOR.md)

## What is measured

Name R = 0–3, A = 10–11 and B = 10–13, with the first owner giving the positive orientation. The strict opening uses 11 and 10. The neighbouring visit uses 10 and 13. These are the three links of the earlier receiver test. Each observer counts its own records from preparation and compares matched counts. The face chart, one field step per count, signed preparation, fixed geometry and exact arithmetic are supplied.

Use the [inherited free field](../../../reciprocal_seam/SPEC.md#electric-seams) with updates

    B′ = B − N E,   E′ = E + M B′,   K = M N.

Here B in the equations denotes the face amplitudes. Prepare zero electric difference and a signed pair of face amplitudes N e_R, where e_R denotes the unit input direction for seam R. This uses the two faces with opposite orientations and the registered area weights. After preparation no drive acts. The divergence vanishes on every count. The receiver reads the signed electric difference against the blank control. Record RR, RA and RB for counts 1 to 51. First readings at A and B are +2/87 and −2/87. The corresponding preparation on bridge 0–16 is zero.

## Exact test of visibility and transfer

The first reading is K e_R. Later readings obey the second-order recursion with coefficient 2I−K. Write W = I−K/2 and Uᵢ for the Chebyshev polynomial of the second kind. Then the count i+1 report at Y from X is

    y_XY(i+1) = e_Yᵀ K Uᵢ(W) e_X.

The real symmetric K is positive semidefinite by the signed, positive-area face step. Its range lies in the divergence-free space, of dimension 105−80+1 = 26 on this connected chart. The static kernel contributes no such impulse response. Form three 26 by 26 matrices from the three traces, with indices 0 to 25,

    G_XY(i,j) = Σ_{k=0}^{min(i,j)} y_XY(i+j+1−2k).

The polynomial product identity gives G_XY(i,j) as the inner product of Uᵢ(W)√K e_X and Uⱼ(W)√K e_Y. The determinants for RR, RA and RB modulo 1,000,003 are **732948, 528346 and 546885**. All denominators are invertible at this prime. Thus all three families span the same 26-dimensional range. Polynomials of one matrix on one initial vector give at most one independent direction per distinct eigenvalue. There must be 26 distinct positive eigenvalues, each with nonzero projection on every selected link. This argument needs no cutoff on a floating-point eigenvector.

Express √K e_A in the R family by solving G_RR c = G_RA[:,0]. Then G_RB c gives the first 26 A-to-B readings with no A pulse used for calibration. **Every predicted fraction agreed** with a fresh signed face-pair preparation N e_A read at B. The first was −2/87. This checks a finite identity on known simulation rules.

## What the numbers resolve

The [register](lines.json) lists each eigenvalue λ, angular frequency ω = arccos(1−λ/2) per matched count and signed sine coefficients λ v_X v_Y / sin ω for unit eigenvector v. The independent modal reconstruction agrees with all three calibration traces and the held trace to absolute tolerance 10⁻¹³. Frequencies span 0.366007 to 1.008749 radians per count. The nearest separation is 0.0034553. The smallest absolute RA or RB sine coefficient is 0.00001559.

For the first held value alone, keeping RR and RA exact and bounding each RB error by ε gives worst-case error ε Σ|cᵢ|, about **4.70 × 10³⁵ ε**. These signs of the errors need not arise from the exact field equations. This is a conditioning warning for unrestricted input errors. It precludes reading the exact inverse as a practical short, noisy spectrometer. The independent numerical comparison uses the known field operator directly.

## A finite-resolution comparison

Use only the frequencies from the [separate field calibration](../../research/observer_clock/action.py) via its [reconstructed matrix](first.py). Assume those frequencies exact, the launch phase and alignment known, and the response a sum of the indicated 26 sines. Keep the same receiver and signed impulse. Collect the three electric traces from R for 512 counts. On this comparison round each signed reading to the nearest multiple of 2 × 10⁻⁷. This is a simulated detector resolution.

The sine matrix X has entries sin(n ωⱼ). Its smallest singular value is about 10.1864. At per-reading absolute error ε = 10⁻⁷, least squares bounds the error of every coefficient by δ = √512 ε / σ_min(X) < 2.222 × 10⁻⁷. All three sets of coefficients clear this margin.

A simple eigenmode has a rank-one response. For its estimated RR, RA and RB coefficients r, a and b, predict the A-to-B coefficient p = ab/r. The unrounded product identity gives the following conservative error radius by expanding the two perturbed numerator factors and bounding the denominator away from zero.

    error ≤ [δ (|a| + |b| + |p|) + δ²] / (|r| − δ)

Each predicted interval excludes zero. The sum of the radii is below 0.000427 in electric units, bounding the pointwise error at any count for this calibrated spectrum. Across the 512 direct A-to-B readings held out of the amplitude fit the largest absolute error was 0.00000407. The numerical comparisons share the field chart. This bound does not cover frequency drift, misalignment or an extra unmodelled line.

**Resolution control.** Shorten acquisition to 128 records. Within the class of independent sine amplitudes, perturb the RA amplitudes along the least resolved right singular vector just enough to remove line 21. The first 128 readings change by less than 4 × 10⁻¹¹ each, well below the stated error. A later reading changes by over 4.5 × 10⁻⁵. This ambiguity concerns the short amplitude fit alone. The perturbed coefficients are a detector control with no claim to realize another complete field law.

## What the charge writes add

On separate copies start with the signed electric increment 3 e_A or 3 e_B, zero face difference and the corresponding fixed endpoint charges. These are the two nonzero terminal increments of the earlier receiver. Keep each charge fixed for the following field steps. The first change relative to that launch is −3 K e_X. The successive differences obey the same second-order recursion, starting with zero prior difference. Symmetry therefore predicts the change at R at count n as **−3 y_RX(n)**. The direct calculation agrees exactly on all 102 comparisons. The first two alternatives at R are −2/29 and +2/29.

This establishes the complete transverse timing contribution on the specified inputs. The face-pair preparation requires a signed apparatus. The fixed charge write is a separate source comparison. No concurrent evolution of matter and radiation or matter response to an incident mode follows from these records. For [row 23](../row_23/README.md) a coupling test still needs calibrated probes of the same interaction, its residual change across independently identified scales and the onset from the lightest charged excitation. Visibility of many geometrical modes alone supplies none of those identifications.

## Replay

Release `20261203-electric-seams-v1`, Level 1, seed 2026120113, mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the enrolled chart. The readings are simulated follow-ups. From the repository root omit `--mounted` to use only the deposited copy.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.joint_field.lines --mounted
