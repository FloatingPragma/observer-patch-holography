# Two binary receiver settings test a monotone change in strength

**Exploratory OW23 comparison.** A receiver splits each sharp pulse, delays one arm by three of its own calibrated face comparisons, recombines and asks one output whether it clicked. A fresh copy tests the other output. The two records favour different frequencies. After accounting for the independently measured kick and the receiver response, the registered high to low strength ratio is **one** on all three contacts. Changing the emission strength by the factor 1 + k/(9 + k) while retaining the sharp kick gives ratios from 1.102 to 1.121. This detects a change if present. The comparison supplies no onset tied to a light charged excitation and earns no promotion.

The numbers are predicted probabilities and finite sampling budgets, with no sampled counts. The archive identifies the contacts and chart. The subsequent source operations, free evolutions and receiver settings are commissioned follow-ups. The archive has no such detector data.

[Predictions](result.json) · [Comparison](study.py) · [Independent checks](test_study.py)

## Preparation and classical calibration

Use all Level 1 strict contacts in release 20261203-electric-seams-v1, seed 2026120113. The manifest SHA-256 is af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3. The source record is row_04/equal_visit on the same law. Use its stationary gradient, declared radiative vacuum, c2 to c5 conventions and both private coins. On fresh copies the two owners compare the charge transfer at the strict write. After one ordinary face comparison they exchange the two stocks in full. After another comparison they return the stock by a final exchange only if it is still displaced. No other service or drive occurs during the waits. This conditional return is an additional preparation step. The source keeps its mark. There is no coherent erasure, selection on a rare source flag, auxiliary light or coincidence test.

The successive writes are (J,−J,0) or (0,J,−J), with equal probability for the two histories and J = ±3 on the contact. Each leaves the same charge arrangement. On the circulating face space take

    B = C A^(-1/2),   K = BᵀB,   Y = I − K/18,
    Ω² = K(I − K/36),   R = Y − i Ω/3.

The sharp calibration copy measures the one-step momentum change u = −BᵀJ/3. On a line of eigenvalue k the frequency angle satisfies cos θ = 1 − k/18. With x = u/3 the radiative amplitude of the later pulse is

    b = (Ωx + i(u − Kx/6)) / √(36Ω).

This is the symmetric momentum convention in row_04/quantum_flight/PROOF.md and the sharp calibration in row_04/equal_visit/PROOF.md. The earlier pulse has amplitude Rb. An independent test replays the original real seam and face updates for every strict branch, including the return, then compares these amplitudes. Either history gives identical binary probabilities below. This use of the two marked histories makes no claim of single-quantum preparation.

The classical reference for a power filter F is C(F) = 3uᵀΩ⁻¹Fu/2. The code computes this from the sharp kick and chart by an inverse square root iteration, without reading any frequency counts. The null direction proportional to √A has zero kick. The registered law gives |bᵢ|² = uᵢ²/(36ωᵢ) on each positive frequency. An imposed multiplier g(k) on that power relative to the unchanged calibration serves as the control. The registered value is g = 1 and the control is g = 1 + k/(9 + k). This control changes the relation between the two readings. It is an alternative response supplied to test resolution.

## What the two bits identify

Assume a lossless calibrated passive splitter, a vacuum ancillary input, one stored arm and one arm advanced by D ordinary comparisons, matched recombination and an ideal on/off detector. Only one output is counted on each copy. The opposite output is discarded. The transfer on the observed output is (I ± R^D)/2 in amplitude, or

    F± = (I ± T_D(Y))/2,   T_D(cos θ) = cos(Dθ)

in power. The coherent no-click probability gives μ± = −log(1−p±), where p± is the click probability. Then 54μ±/C(F±) is the mean of g weighted by uᵢ²F±ᵢ/ωᵢ. Any unknown common detector efficiency cancels in the ratio. Supply the relative efficiency, delay, kick response, absence of background and the coherent preparation. A frequency-dependent detector loss is degenerate with a frequency-dependent strength.

The chart bound k ≤ 9 gives 0 < θ ≤ π/3. Thus D = 3 makes H = F− strictly increasing. Normalize uᵢ²/ωᵢ to unit total and call its weighted mean of H equal to h. The measured high minus low gain is

    Δ = Cov(H,g) / (h(1−h)).

Twice the covariance is the weighted sum over all pairs of (Hᵢ−Hⱼ)(gᵢ−gⱼ). Every term has the same weak sign for monotone g. **Equal normalized gains force any monotone response to be constant on the illuminated frequencies.** All 26 are illuminated on these contacts. For a fixed cut at k = 4.5, half the chart bound, define Δband as the upper minus lower sharp-weighted average of g. Decompose the covariance into within-band and between-band terms. For nondecreasing g the within-band terms are nonnegative. Dividing the between-band term by h(1−h) gives λΔband, where λ is the lower band's fraction in the plus output minus its fraction in the minus output. Thus |Δ| ≥ λ |Δband| for either monotone direction. The three λ values are 0.5171, 0.5921 and 0.5535.

| Contact | Registered click % (+,−) | Planted click % (+,−) | Planted gain ratio | Planted lower limit | Planted disjoint ratio |
|---|---|---|---|---|---|
| 1–3 | 0.2293, 0.7539 | 0.2846, 1.0299 | 1.101784 | 1.009556 | 1.151030 |
| 10–11 | 0.3382, 1.2823 | 0.4185, 1.7742 | 1.120541 | 1.043673 | 1.169534 |
| 25–66 | 0.2731, 1.5776 | 0.3446, 2.2069 | 1.111679 | 1.033105 | 1.140134 |

Calibrate a common μ/C once on the plus output at 1–3, D = 3. Predict all 41 other probabilities at D = 1, 2, 3, 13, 150, 151 and 1024. The largest registered error is below 7 × 10⁻¹⁵. The planted error reaches 0.00252. These delayed outputs cannot identify an arbitrary curve. Across three contacts they constrain at most 3 × (1 + 7) = 24 linear combinations of 26 powers. The test constructs a positive nonmonotone alternative with a 25% excursion that leaves every one of those predictions unchanged.

## Disjoint bands without a frequency sorter

For arbitrary coherent line powers, the chart fixes a bank of delays before the outcome comparison. Solve for signed weights w such that Σ wⱼ Fⱼ is the projector onto k < 4.5. Use the direct setting minus this projector for k > 4.5. There is no line on the cut. The design uses the calibrated frequency support to choose the settings. The counter never resolves a line. Minimizing the sum of absolute coefficients among the direct setting and both signs through delay 256 yields 27 settings including direct. The operator residual checked against a matrix sign projector is 7.92 × 10⁻¹⁵ or less. The weighted sum of the measured μ values gives the total power in that band. Divide by its own sharp calibration and multiply by 54.

Other in-chart frequencies outside the selected band cancel in the inferred mean even with arbitrary coherent powers there. They can still affect sampling noise. The control in test_study.py changes upper-band powers and checks the recovered lower result. Applying the weights to raw clicks instead would leak the other band. Extra uncalibrated modes or a general noncoherent mixture invalidate the inference. The two-setting version uses overlapping bands and cannot remove arbitrary redistribution within them.

## Finite sensitivity

For D = 3 allocate 4,000,000 independent trials per contact and port. At risk 0.01/6 per tail take one-sided Clopper–Pearson upper bounds for plus and lower bounds for minus. Form the lower ratio limit from those bounds and multiply by 0.998/1.002 for an allowed ±0.2% systematic error per reference. Simultaneous coverage is at least 99%. Under the nominal planted probabilities, use the adverse binomial quantile in each of the six directions at the same risk. With probability at least 99% all six observations are at least as favourable as this event requires. The resulting worst lower limits are in the table. These are separate coverage and power statements.

For the disjoint comparison assume exact calibration and 0 ≤ g ≤ 1.5. Split 30 million trials per contact in proportion to the larger absolute coefficient of its two bands, rounding up to 30,000,012. With Nⱼ trials and click upper bound Pⱼ = 1 − exp(−1.5 Cⱼ/54), put

    t = log(2 × 3 × 27 / 0.005)
    hⱼ = √(2Pⱼ t/Nⱼ) + 2t/(3Nⱼ).

By Bernstein and a union bound, all frequency-of-click errors are at most hⱼ except with probability 0.005. The Taylor remainder of −log(1−p) then contributes at most Σ |wⱼ| hⱼ²/(2(1−Pⱼ−hⱼ)²). For the linear part of each of the six estimates use independent centred Bernoulli sums with

    V = Σ wⱼ² Pⱼ/((1−Pⱼ)Nⱼ),   b = max |wⱼ|/((1−Pⱼ)Nⱼ),
    t′ = log(12 / 0.005).

The simultaneous linear error bound is √(2Vt′) + 2bt′/3, with another failure probability of at most 0.005. Scale both terms by 54 divided by band calibration. Summing each pair gives high minus low error bounds 0.08092, 0.06346 and 0.06668, respectively. The planted differences 0.18535, 0.20813 and 0.17582 exceed twice these bounds. There is no sensitivity claim for arbitrarily small changes.

## Reproduction

Run from the reverse-engineering-reality repository root. The mounted option also cross-checks the release manifest and archive on My Passport. Omitting it uses the bundled archive.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_23.port_delay.study --mounted
    .venv/bin/python -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_23.port_delay.test_study

The JSON contains the click probabilities, sharp normalizations, projector design and bounds. The frequency angle and band edge are calibrated receiver quantities. Nothing in this experiment ties the edge to an independently selected source size or mass, measures the static interaction price, or establishes running on the registered law.
