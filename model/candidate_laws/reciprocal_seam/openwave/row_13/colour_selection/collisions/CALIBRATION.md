# Can six holders compare the same four colour settings?

**Six signed port turns per occupied colour suffice for each Fourier setting.** The computational setting Z needs none. Use one common setting on the six holders of a fresh three-odd copy. The four settings cost 0, 36, 36 and 36 single-stock turns, 108 altogether for one copy each. Each copy also needs the three parity comparisons and six sharp colour reads. Detector controls, custody, routing, rejected preparations and repeated sampling are separate costs.

[Pulse words and certificate](calibration.py) · [Five-level check](test_calibration.py) · [Earlier colour apparatus](../../../row_12/transported_colour_control.py)

## Pulse certificate

Use the same adjustable signed exposures as the earlier instrument. On the colour subspace port p acts by I + (exp(iθ)−1)Pₚ. The complementary weak block may turn but cannot mix with colour. All three colour labels have the same charge. The [primitive projector](../../../row_02/defect_comparison/blind_spectroscopy/phase_access.py) is (I−vvᵀ−i[v]×)/2 for the unit vector of the oriented port. This detector requires adjustable angles, calibrated stock and port frames, common addressing and a computational colour reader. A single fixed π/6 pulse menu does not supply those angles.

Let ω be the primitive cube root exp(2πi/3). The three target bases have columns Bₖ(r,j) = ω^(kr²+rj)/√3 for k = 0,1,2. Apply ports **4,1,8,9,6,11** in chronological order. For integer t at that position in `TANGENTS[k]`, θ = 2 arctan(t/10¹⁴). Measure Z. For the product U only the off-diagonal entries of UBₖ matter. A common U on an odd pair acts on missing colours by det(U) times the complex conjugate of U in cyclic orientation. This can interchange the two chirps and permute labels together.

The constants were found by numerical least squares. The certificate uses rational arithmetic. The two nonzero coordinate magnitudes of each port are √((5±√5)/10). The code brackets them and 1/√3 within 10⁻¹⁸. Thus each vector error is below 2 × 10⁻¹⁸, each projector error below 4 × 10⁻¹⁸ in operator norm by the outer product and cross product formulae. The pulse phase is the exact rational complex number (1+ix)/(1−ix), x=t/10¹⁴. Each turn error is below 8 × 10⁻¹⁸. Telescoping six products including the Fourier matrix gives operator error below 10⁻¹⁶. The same bound holds with one turn replaced by its derivative i exp(iθ)Pₚ.

The computed off-diagonal Frobenius norm is below 1.4 × 10⁻¹⁴. For the exact unitary it is below 1.5 × 10⁻¹⁴. Replacing each diagonal by its phase costs at most another copy of the squared off-diagonal norm in squared distance, by column normalization. The word therefore implements the measurement to **2.5 × 10⁻¹⁴** in operator norm up to irrelevant output phases. Each collision event touches four holders. The probability error is at most the sum of their operator errors by tensor telescoping and pure-state trace distance, also for mixtures. Nine non-Z events cost at most **9 × 10⁻¹³** in C. This covers compilation alone. Common exact rotations of all six preserve the determinant and its zero collision score.

An exact real-angle solution exists nearby. Let f be the six real and imaginary strictly upper entries of UBₖ. With the rational preconditioner W checked in the code, ‖W‖∞ < 100 and ‖I−WJ‖∞ < .001 for the rational derivative J. The true Jacobian differs in row norm by less than 10⁻¹⁴. Each second partial of f has magnitude at most one by unitarity and projector norm. In an angle cube of radius 10⁻¹⁰ the Jacobian changes by at most 36 × 10⁻¹⁰ in row norm. Hence θ ↦ θ−Wf(θ) has contraction factor below .002 and moves the centre less than 1.5 × 10⁻¹². It maps the cube into itself. Its fixed point solves f = 0 since W is invertible. A triangular unitary is diagonal. The printed words use the finite accuracy bound above.

## Independent checks between holders

Merely agreeing on labels is insufficient. Repeat Z under all four names and a product of the three different missing labels gives C = 0, whereas the calibrated four give 3. Cyclically relabelling both readers of one contact gives 4 on the determinant instead of zero.

A conditional calibration needs no external colour orientation. Assume lossless sharp readers, faithful inverse preparation and transport of the same colour labels used in the parity comparison. Use separate pilots before interpreting the selected copies.

1. One reference holder prepares each of the twelve basis vectors by inverse turns on a sharp label. Transport to each other holder and check the same setting. Require wrong-label probabilities ≤ η.
2. At the reference prepare each label of the first basis in each unordered pair of settings. Read the other basis. Require each of the nine transition probabilities to be within μ of 1/3.

This uses 60 transported and 18 local pilot inputs. For one trial each the turn cost is 30 times the sum of the four word lengths plus three times the sum of their pairwise length sums, **702**. A transposition to a holder at contact distance d costs 2d−1 booked full exchanges along a path and back except the last edge. For equal-charge endpoints intermediates and all currents return within a block with no intervening face step. Each remote holder needs twelve such pilot deliveries. Require calibrated routes and identical reader operation on pilots and on experimental copies.

After phase alignment the three column errors of a remote basis have summed squares ≤ 6η. Substituting the reference bases in all collision probabilities costs at most 40√(6η), since each remote holder enters two comparisons in each setting. For the reference, let D sum the twelve projectors onto two identical basis vectors. Its support is symmetric and its trace is twelve. Expanding tr(D²) gives

    ‖D−2P_sym‖²_F = Σ_{b≠c,i,j} (|⟨bᵢ,cⱼ⟩|²−1/3)² ≤ 108μ².

Conjugating both bases leaves that bound unchanged. On the three encoded comparisons the additional cost is ≤ 3√108 μ. This route bounds the actual measured frames directly and needs no extra compilation allowance. A biseparable exclusion requires an upper confidence bound on C **plus** these errors below two under the three-odd support assumption. No pilot precision, sampling precision or parity fidelity was measured here.
