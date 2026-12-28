# Can two disappearance measurements predict a third flavour channel?

**OW-10 · Conditional prediction.** Ada releases an electron-flavour or muon-flavour neutral excitation. Bea measures how often the initial flavour returns as the independently calibrated baseline and energy change. In a closed, coherent three-mode vacuum experiment, these two survival curves can determine the three PMNS angles. They also predict a held mean of electron-to-muon and muon-to-electron appearance, even when those two probabilities differ. One further directional measurement can select which probability belongs to which channel. The reference law has yet to supply those flavour-resolved propagation records.

## Recovering the angles

Identify three mutually exclusive, exhaustive flavour tags by physical production and detection reactions. Calibrate backgrounds, losses and misidentification on independent preparations at the relevant energies. Retain the number of releases. A fraction conditioned on a detected event needs its flavour-dependent acceptance. Carry the same preparation and readout across the baselines. Calibrated local clocks and ranges must give a common phase law for the propagating modes; an unverified conversion from contact count to L/E would leave that law open.

Let hᵢ = exp(−iφᵢ) be the mode phases and wᵢ = |Uαᵢ|² the nonnegative weights for one flavour α. Stable unitary mixing at preparation and detection gives

$$1-P_{\alpha\alpha}=2\sum_{i<j} w_i w_j\,[1-\cos(\phi_i-\phi_j)].$$

Three independent rows of the bracketed phase factors determine the three pair products. For nonzero weights, w₁ = √[(w₁w₂)(w₁w₃)/(w₂w₃)], and cyclic permutations give the others. Check positivity and unit row sums. Apply the inversion separately to flavours e and μ. With the mass-mode labels independently identified in the standard convention,

$$\sin^2\theta_{13}=w_{e3},\quad
\sin^2\theta_{12}=w_{e2}/(1-w_{e3}),\quad
\sin^2\theta_{23}=w_{\mu3}/(1-w_{e3}).$$

This requires distinct resolved phase differences, a common mode assignment between the runs, and a well-conditioned inversion. Survival alone permits relabelling the mass modes and reversing the signs of all phase differences. Named mixing angles and a directional phase convention require resolving the relevant ambiguities. The quotient formulas above apply when their denominators are separated from zero. Propagate the measurement intervals through the fit; discard a claimed resolution if its intervals include multiple assignments. The existing finite reader proves the product inversion on its specified three-phase clock. [Survival theorem](../../../../../Lean/Screen/NeutralFlavourReadout.lean#L32)

## Holding out the appearance channels

Column normalization fixes wτᵢ = 1 − weᵢ − wμᵢ. This predicts τ survival at a held baseline without preparing a τ-flavour beam. A closed unitary transition matrix has unit row and column probability sums. Adding the e and μ source rows and subtracting the τ detector column gives

$$\frac{P_{e\mu}+P_{\mu e}}2 = \frac{1-P_{ee}-P_{\mu\mu}+P_{\tau\tau}}2.$$

This predicts the average under interchanging **source and detected flavour**. Identifying it with a particle/antiparticle average also needs their conjugate propagation in vacuum. Matter-dependent phases, absorption, extra unobserved modes or changed detector efficiency require their own tests. [Finite sum proof](Appearance.lean)

Two individually plausible survival spectra can still fail the joint test. Set ℓᵢ = weᵢ wμᵢ. The complex numbers zᵢ = Uμᵢ Ueᵢ* must sum to zero by orthogonality. Consequently

$$4J^2 = 4\ell_1\ell_2-(\ell_3-\ell_1-\ell_2)^2,\qquad
J=\operatorname{Im}(z_1\bar z_2).$$

A negative right-hand side rules out the shared three-mode unitary description. For example, weight rows (0.8, 0.1, 0.1) and (0.19, 0.80, 0.01) have normalized entries and leave all three complementary weights positive, yet give **−0.004721**. A resolved negative value in measured data would challenge the common apparatus, phase or propagation assumptions.

Write Δᵢⱼ = φᵢ − φⱼ. The forward prediction is the reciprocal average above plus 2J(sin Δ₁₂ + sin Δ₂₃ − sin Δ₁₃). The reverse prediction subtracts the same term. A directional calibration at one setting with a resolved nonzero odd contribution therefore predicts both channels at other settings without adjusting the sign again. A three-mode Fourier matrix and its complex conjugate give the same survival on *all* phase settings, but forward appearance at one setting is **1 versus 0**. Thus even exact disappearance spectra alone leave a real experimental ambiguity. [Area and sign checks](Appearance.lean)

An exact synthetic example sends six survival readings to the decoder, three in each input flavour. On a new phase setting it predicts a reciprocal average of **0.496526**. One directional reading at a different setting selects **0.563411 forward and 0.429642 reverse**. These are checks of the inference on a chosen unitary matrix. The physical target is the measured neutrino angles and held rates. [Exact inputs and independent matrix evaluation](check.py)

## What the native detector resolves

On the complete Level 202 capture guide, receiver 8·4²⁰² + 18 reads a signal at credit 2, 1 or 3 for launch offsets 0, 2 or 4. Shortening one clock rail gives 3, 1 or 3 on the same three preparations. The checker verifies all 48 matched readings against bilateral tickets. For this **signal-rank detector**, the long clock has response matrix of rank three; the shorter clock has rank two and annihilates the population difference (1,0,−1). Moving all population from offset 0 to offset 4 would be invisible with the shorter clock at any baseline. The long clock distinguishes those alternatives in these records. The detector distinguishes launch arrangements; direct deposition can reproduce its readings. These arrangements have no established identification with the three neutrino flavours. [Native preparation, clock controls and direct deposition](../../experiments/particle_identification/families/capture_clock/README.md)

The next physical comparison needs independent flavour tags, a complete calibrated detector and two resolved survival spectra of the same propagating neutral modes. With those premises established, the angles and held appearance readings become predictions from the law's own measured inputs. Run `python3 -B check.py` with SymPy to reproduce the synthetic controls and native detector comparison. From `Lean/`, run `lake env lean ../model/candidate_laws/level_indexed_repair/openwave/flavour_survival/Appearance.lean` to check the probability and triangle identities.
