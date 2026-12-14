# A local check of the signed wave speed

**The two ends of the central cell record equal currents.** At positive pitch π/2 a branch carries 1/√3 of the reconstructed marker population of one cell across each boundary per sweep. The other branch reverses the current. Three fixed inputs recover the same numbers without supplying either branch as a preparation.

[Single-site hit probabilities](cell_current.json) · [Replay](cell_current.py) · [Checks](test_cell_current.py) · [Independent phase calibration](dispersion_survey.md) · [Volume test](../row_26/rim_action.md)

## 2a · Four observers count hits

Use the same calculated Level 4 follow-up on 288–291–290–481–483–480, numbered from zero. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the charge, exterior and priorities fixed. One sweep consists of two continuing records including waits. A serves 12,34 and B serves 01,23,45.

Use the [signed preparation](dispersion_survey.md) I/729 + tD ± h(|ψ⟩⟨ψ|−Π/6), t=1/128 and h=1/32768. Here D is the selected source less the dephased launch and Π projects onto the six marker words. The supplied preimage ψ leaves the three cells 01,23,45 at count one with the same unit spinor and respective amplitudes (−exp(−ik),1,−exp(ik))/√3. Supply matched trials, a common colour basis and the sign label. On separate copies at counts two and three each of 291,290,481,483 reports whether it sees colour 2. Keep misses. The tracial contribution to each hit is 1/3.

From the two hit probabilities at site j compute Fⱼ = (P₊−P₋)/(2h)+1/6. The source cancels. Let n be F₂+F₃ at count two and Δ mean count three less count two. Record order in the receipt is site then preparation sign (minus, plus) within each stop. Read currents to the right in the order

    −ΔF₁/n,   ΔF₂/n,   −ΔF₃/n,   ΔF₄/n.

Each pair of readings agrees by conservation on its contact. Equality across the two contacts is an extra check. The [five source arms](../row_26/six_radii.md) give identical single-site hits since each has uniform marker positions through both layers. The receipt stores these hits once. The [rotated E and D control](dispersion_survey.md) also has uniform single-site colour marginals, even on the held guide. Two-site answers can still separate those sources.

| Positive k | Positive phase branch | Negative phase branch |
|---|---:|---:|
| π/3 | √(3/7) | −√(3/7) |
| 2π/3 | 1/√5 | −1/√5 |
| π/2 | 1/√3 | −1/√3 |

All four readings agree with the table. Reversing k reverses every entry. As a control [hold 288](../row_26/mechanical_wall.md) through B, keeping the count-one preparation. At π/2 the 12 reading becomes (s√3−1)/4 for branch sign s, while 34 still gives s/√3. The first change is already visible at 290.

## 1 · Why the current is a derivative

In one cell let P project onto its first site, B be the internal turn and A(k) the cross-cell turn on this wave. The latter has diagonal (1−i)/2 and off-diagonals −(1+i) exp(∓ik)/2 in upper, lower order. Strip the common phase by writing U=iA(k)B. This is the repeated interior symbol. At count three the entire input needed by the central cell lies within these three cells.

    A(k) = exp(−ikP) A(0) exp(ikP)
    i U† ∂ₖU = U† P U − B† P B.

The right side measures the central first-site population gain per unit cell occupation. Here n=1/3. On the spinor with U eigenvalue exp(−isω), differentiating the eigenvalue equation gives its expectation s ∂ₖω. The two spinors are the eigenvectors of (U†−U)/(2i), with eigenvalues s sin ω. The [local phase identity](dispersion_survey.md) gives cos ω=(1+cos k)/2, 0<ω<π/2 on these pitches. Hence ∂ₖω=sin k/(2 sin ω). The total central occupation returns to n on either spinor, giving the second current.

## 2a · Recover both currents with fixed inputs

Use only the survey's three count-one spinors X,Y,Z in that order, (1,1)/√2, (1,i)/√2 and (1,0). For each input b measure the four currents as above. On fresh copies at count three project the central pair onto each of the same three rays a. Use the pair version of F with tracial background 1/9. The matrix Rₐᵦ=6Fₐᵦ−1 is the Bloch rotation of U, since the central cell has weight 1/3. Its oriented axis is

    u = (R₃₂−R₂₃, R₁₃−R₃₁, R₂₁−R₁₂) / (2 sin(2ω)).

Normalize the numerator directly. The sign follows from 0<2ω<π. The current operator is traceless as a difference of rank-one projections. Its values on X,Y,Z are therefore its three Pauli coefficients. Their dot product with ±u gives the two measured branch currents. The calculation uses no group speed as input. An additional [test](test_cell_current.py) at π/4 returns √((2+√2)/(6+√2)) for the positive branch.

**Resolution.** For exact settings and absolute hit errors ε put δ=ε/h. Each F costs at most δ, and n and each current numerator at most 2δ. At n=1/3 and current magnitude at most one the ratio error is at most g=12δ/(1−6δ) for 6δ<1. Each rotation entry costs 6δ. The axis numerator has error at most 12√3δ and true norm above .968. Normalization costs at most twice that error divided by the true norm when the error is smaller than the norm. The current operator has norm at most one. At ε=10⁻¹⁰ the direct error is below .00004 and the fixed-input error below √3 g + 24√3δ/.968 < .00021. These bounds concern calculated probabilities and assume exact preparation.

## 2b · What this says about a ray

This verifies a flux per unit reconstructed occupation in cells per two-count sweep. The input already extends across the guide. No receiver has timed a localized packet crossing a ball. The identification with speed in a shared geometry still needs propagation, length and clock calibrations and the same dispersion in the sampled directions. Additive sources disappear from the sign comparison by construction.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.cell_current"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_cell_current"
~~~
