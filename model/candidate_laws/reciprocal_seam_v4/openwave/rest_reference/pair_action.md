# A frequency law from two local turns

**A stationary beat and charge readings predict two moving frequencies.** In the repeated guide the entire pair drifts. The separation grows with pitch. Keeping both effects predicts a reserved beat much better than the leading square root. Neither frequency is yet a particle mass.

[Rates and predictions](pair_action.json) · [Replay](pair_action.py) · [Tests](test_pair_action.py) · [Finite implication](PairAction.lean) · [Charge-only drift](centre_current.md) · [Moving clock](moving_clock.md)

## 2a · The measurements

Use [entry 1235 and its gates](branch_ratio.md) on Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive supplies the initial guide. These are simulated follow-ups on a supplied 212-seat continuation. Each sweep counts two continuing local writes. Keep one lower and one upper in either order, with the same electric account, uncompensated turns and two matchings. No added work or time variable enters the law.

For each electric setting f, superpose the two stationary profiles at cell pitch π with relative phase z = 1,i,−1,−i. The lower covers five cells with equal magnitude, the relative separation reaches 96. On independent copies holder 1370899719 records presence of the lower at writes 0,2,4. Normalize each launch by its own squared norm N_z. From the all-attempt probabilities form

    C_n = Σ conjugate(z) N_z p_z(n) / 4,     m = −arg(C₂/C₀)/2.

The smallest contrast exceeds .044. C₄ agrees with C₂²/C₀ within 10⁻¹². Erasing the relative phase kills the signal. With exact controls, absolute rate error 10⁻⁹ changes m by less than 4.6 × 10⁻⁸ rad/sweep, since ΣN_z=8 and each angle error is at most asin(2 × 10⁻⁹/.044).

Reserve both signs of q=.04. Compare each line at π+q against itself at π with the [two holders' terminal ports](branch_ratio.md). The adjacent cell checks q. Call the signed shifts −X and Y. The mean drift is D=(Y−X)/2. The half-splitting is W=m+(Y+X)/2. The same rate error on each summed port contributes less than 1.5 × 10⁻⁸ to each shift using |C|>.14. These are sensitivity estimates on prepared copies. The digits below are simulated central values.

## 1 → 2a · Deriving the local action

The isolated pair has even analytic frequencies near π. Write t=q². Use s in sweeps and r in cells as continuous interpolation variables, with plane wave exp(iqr−iωs). In the frame rotating at the rest centre the two frequencies D±W give the scalar quadratic action density

    |(i∂_s − D(−∂_r²))φ|² − φ* W²(−∂_r²)φ,
    D=d₂t+d₄t²+O(t³),   W²=m²+c²t+γt²+O(t³).

This is one local long-wavelength representation of the measured branches, on the chosen phase lifts. It fixes the free dispersion in one spatial direction. The normalization, interactions, additional spatial directions and connection to spacetime stress require separate measurements. See the [clock action](../../research/observer_clock/ACTION.md).

| f | m (rad/sweep) | c² | γ | d₂ | d₄ |
|---|---:|---:|---:|---:|---:|
| −1 | .005269874 | .199797701 | −.0166152 | −.00074731 | −.02134 |
| 0 | .015751181 | .198163131 | −.0439453 | −.00679070 | −.19790 |

Every coefficient comes from the two turns at rest. Compare the leading and fourth-order square roots directly at the reserved q, without expanding the final root.

| f | Measured W−m | Leading error | Fourth-order error | Measured D | Drift error through q⁴ |
|---|---:|---:|---:|---:|---:|
| −1 | .013368925 | 1.155 × 10⁻⁶ | 1.43 × 10⁻⁸ | −1.2543 × 10⁻⁶ | 3.98 × 10⁻⁹ |
| 0 | .008019454 | 2.474 × 10⁻⁶ | 1.08 × 10⁻⁷ | −1.1410 × 10⁻⁵ | 3.78 × 10⁻⁸ |

The improvement exceeds 80 and 22 times on the central values. This checks a finite prediction. It supplies no Taylor remainder bound at that pitch. The charge-only comparison independently resolves the sign of D.

## Why two constant rest energies fail

The [mass-shell identity](../../../../../Lean/Geometry/MassShellKinematics.lean) and [record increment](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) require a common physical momentum and energy calibration. Test that premise on these two measured shifts. Write

    X = a t + x t² + z t³ + …,     Y = b t + y t² + w t³ + … .

If both absolute frequencies obey square roots for any common squared momentum h(t), then

    X² + 2 M₋ X = h(t) = Y² + 2 M₊ Y.

At first order M₋ a=M₊ b. Setting a common zero between the lines also gives M₋+M₊=2m, hence the provisional values 2mb/(a+b) and 2ma/(a+b). At fourth order the left side exceeds the right by at least a²−b² in the coefficient of t², since a>b>0 and xb>ya. The respective lower bounds are .0566 and .1708. [Lean](PairAction.lean) proves the local contradiction for nonnegative M₋, without assuming a smooth momentum ruler or fixing the zero. The numerical hypotheses come from the interval calculation below.

Even two different constant gains cannot rescue this particular assignment. After scaling write Y²=λX²+2αX−2βY with λ>0 and α≥0. The first-order balance gives β=αr with r=a/b. Thus

    (Y/X)² = λ + 2α Q,    Q=(X−rY)/X²,
    Q′(0) = (z−rw)/a² − 2(x−ry)x/a³.

The left side decreases at zero since xb>ya. The right side cannot decrease because Q′ exceeds .35 and 3.9 respectively. This extension uses the sixth-order enclosure and ordinary series algebra. A physical pitch-dependent centre term, a different observable or a limit of changing preparations is a separate hypothesis. See [reference stability](reference_slip.md).

<details>
<summary>How the numerical bounds retain every exit</summary>

Let V(q) be the one-sweep operator on the full relative line and V_j its power coefficients. Only the second matching can cross a cell. The two crossing directions act on disjoint input and output subspaces of that matching, giving ‖V_j‖≤1/j! for j>0. For a simple multiplier λ with normalized v₀ choose ⟨v₀,v_n⟩=0 for n>0. Equating coefficients gives

    F_n = Σ_{j=1}^n V_j v_{n−j} − Σ_{j=1}^{n−1} λ_j v_{n−j},
    λ_n = ⟨v₀,F_n⟩,      (V₀−λ₀)v_n = λ_n v₀−F_n.

Use finite trials w_j and z_j for v_j and λ_j. Apply the complete operators to their zero extensions in 128-bit ball arithmetic. The [arc and rank check](test_branch_ratio.py) and the enclosed pair separation give a chord gap δ=.009 to the other spectrum at rest. Let d₀ bound the normalized vector residual plus the radial multiplier error. Projection onto the isolated line bounds the phase-aligned vector error by E₀=|‖w₀‖−1|+2d₀/δ. For trial source F̂_n use

    T_n = Σ_{j=1}^n E_{n−j}/j!
          + Σ_{j=1}^{n−1} (|z_j| E_{n−j} + d_j (‖w_{n−j}‖ + E_{n−j})),
    d_n = |⟨w₀,F̂_n⟩−z_n| + E₀ ‖F̂_n‖ + T_n,
    R_n = (V₀−z₀) w_n + F̂_n − z_n w₀,
    E_n = |⟨w₀,w_n⟩| + E₀ ‖w_n‖
          + (‖R_n‖ + d₀ ‖w_n‖ + |z_n| E₀ + T_n)/δ.

Here T_n bounds the source error and d_n bounds the multiplier coefficient error. Odd multiplier coefficients vanish by reflection. The last line follows by projecting out v₀ and inverting on its orthogonal complement. The signed imaginary parts of z_j conjugate(z₀) have errors at most d_j+d₀|z_j|. Restoring the cubic sine correction at j=6 gives the angular coefficients. [Tests](test_pair_action.py) check the inequalities, retained exits and held-pitch residuals. JSON numbers are rounded centres.

</details>

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.pair_action"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_pair_action" "$p.test_branch_ratio"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/rest_reference/PairAction.lean)
~~~
