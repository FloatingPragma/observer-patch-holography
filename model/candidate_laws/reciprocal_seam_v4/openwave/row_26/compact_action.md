# Can one compact source account for the three cap responses?

**Adding face 128 reverses the effect of changing the relative sign of the launches. The three readings together rule out any two common radial weights, even with a different signed mass and profile for every preparation.** The exclusion allows .004 additional error per measured entropy slope. It tests the chosen field register as a proposed compact source for gravity.

**2a to 2b.** The readings test two geometric consequences. [Allowing a wider source](../row_19/shell_reversal.md) forces a regional reversal. [Fixed-volume stationarity](area_reversal.md) would require a reversal in the boundary response.

[Receipt](compact_action.json) · [Replay and two checks](compact_action.py) · [Local source and current](crossing_action.md) · [Earlier compact test](../row_19/regions.md)

## Three comparisons on one preparation family

Use the [two impulses](flux_pair.md) on observer 0's Level 3 chart, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Hold matter fixed. The wiring is archived. These simulated preparations and readings use the inherited free field in unit-action coordinates.

At release the holders 84–87 add centred flux (x,−x) on 40,41. Holders 121–126 add (y,−y) on 33,49. Give the whole launch a fair random sign and admit it with small probability t into the c5 reference. Leave both choices unread. On independent copies, **before propagation**, the cap observers compare the [joint entropy](cap_mix.md) of all potential differences and centred fluxes, keeping the total flux. Its distribution is unchanged. The table gives right derivatives at t=0 in nats. At a later stop on separate copies, the [three squares at observer 124](crossing_action.md) can recover the input moments. They do not set the cap entropy calibration.

| Faces | x alone | y alone | x=y=1 | x=1, y=−1 |
|---:|---:|---:|---:|---:|
| 8 | 3.557792 | 2.777715 | 6.365698 | 6.305316 |
| 12 | 3.895357 | 2.995948 | 6.936053 | 6.846556 |
| 13 | 6.142863 | 2.998750 | 9.095104 | 9.188121 |

The row gives α, β and α+β±γ for slope α⟨x²⟩+β⟨y²⟩+γ⟨xy⟩. Randomizing the relative sign independently removes the last term and makes the last two columns coincide. The first two caps are the existing .30 and .35 radian groups around face 40. The next larger group at .37 adds one receiver. The choice was exploratory. The proof fixes the face lists, not the physical interpretation of the angles.

## What fails regardless of the radii?

Suppose the three registers are concentric proper balls for the same observer and event. Suppose each contains the full first variation of the source in each trial, including any relevant support and controller. Use the same reference and first-order regional calibration across preparations. The [compact-kernel implication](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2553-L2569) requires

    Sᵢⱼ = Aᵢ Mⱼ + Bᵢ Iⱼ.

For a flat ball A and B are proportional to R and −1/R. The [round version](shell.md#when-the-source-is-compact) also has just two common weights. Neither positivity, equal total energy, a surveyed radius nor a common gain across rows is needed for rank at most two. Even averaging signed contributions over the same clock samples works if the weights are fixed and the support stays enclosed.

Take M to be the table's first, third and fourth columns. For the printed approximate inverse D in the receipt, integer arithmetic gives

    ‖I−DM‖∞ + 3 (.004110) ‖D‖∞ < .955.

Here the norm is the maximum absolute row sum. Thus even perturbing every entry by .004110 leaves the matrix invertible by the geometric series. This includes .000110 numerical allowance below and .004 additional error. The independent matrix of α, β, γ also passes with upper bound .928 for .002111 per entry, including the final rounding. See the [finite rank proof](../../../reciprocal_seam/openwave/experiments/loop_caps/CapRank.lean). The nominal inverse has large coefficients, so the error allowances matter.

The signed test leaves open extended stress, an additional regional term, appreciable finite-size corrections or a different physical register. Containing the four displaced faces is a fact about the detector. It does not prove compact support of physical stress. The [local conservation identity](crossing_action.md) still holds. These comparisons do not identify proper regions, a stationary source, a gravitational coupling or a curvature response.

## Check the nearly pure oscillators

The main replay uses no cutoff on occupation. The smallest conditional symplectic eigenvalue in the last cap is close to ½. The following bounds certify the inversion on the stated chart. The separate test differences the Gaussian entropies directly after adding displacement noise with covariance t times the selected outer product. This has the same first derivative as the rare impulse by the [modular first law](../joint_field/pair_region.md#why-the-reading-is-an-entropy-derivative). It agrees to .0001 using a one-sided cubic difference at step 10⁻⁸. The certificate does not depend on this differencing accuracy.

1. **Vacuum from free responses.** Write L=CᵀC, A for the diagonal chart areas, K=A⁻¹L. Launch a unit potential on each of the thirteen faces, with zero raw flux increment. From q₋₁=q₀ advance q′=2q−q₋−Kq/9. Only differences of q are used, obtainable by seam sums. The [Legendre filter](../../../reciprocal_seam/openwave/experiments/loop_caps/README.md#reconstruct-the-modular-generator) through order 780 on these 1,560-count response histories gives H=[K(I−K/36)]⁻¹ᐟ² modulo the constant mode. This is a numerical calibration of the prescribed vacuum, without a claim to an archived record of this length or precision.
2. **Frequency and rounding bounds.** On this chart the degree is at most six times the area, not necessarily equal. The spectrum of K is in [0,12]. Add the area-weighted projection onto constants. An integer inverse proposal of norm at most 15 gives residual below .01, hence every positive eigenvalue exceeds .06. This suffices for the same filter since cos²θ=(1−λ/18)²≤960/961. The truncation error is at most (31/3)(15/16)⁷⁸¹ plus 781×10⁻³¹ for weights. Conversion to one entry costs less than 4 by the square root area ratio. Rounding each update to 10⁻³⁰ costs at most 28 n(n+1)10⁻³⁰/2 per entry at count n by the sine multiple-angle bound, including the zero mode, since √(640/(5/6))<28. The filter's absolute weight sum is below 100. Combined error is below 10⁻¹⁹. With sixfold area at most 71, row norm of L at most 142 and checked high limb at most 8×10¹⁵, the large update numerator is below 5.7×10¹⁸. The low limb and inverse checks also fit signed 64-bit integers.
3. **Use the centred flux convention.** Let J difference the other cap faces against the first. Restrict products to the cap after applying the full operators. Position-difference covariance X is J H A⁻¹ Jᵀ/2. The centred flux covariance Y is (L−L A⁻¹L/36) H/2 with all cap fluxes retained. The cross block vanishes. These follow from position and centred momentum variances 1/(2ν) and ν/2 in area-scaled modes, ν²=λ(1−λ/36). Both readings remove the constant ambiguity. The second left factor has norm below 190. Allow 10⁻¹⁶ per covariance entry including the final 10⁻²⁰ grid.
4. **Bound the modular integral.** Put V=diag(Y,X), B with off-diagonal blocks Jᵀ/2 and J/2, and b=(flux displacement,0). The slope equals ½ times the integral from 0 to 1 of bᵀ(V+tB)⁻¹b. To see this, replace one flux by the total and eliminate it by a Schur complement. It commutes and has zero displacement. The other fluxes are conjugate to Jq. Diagonalize into conditional oscillator pairs with equal variances μ. The flux coefficient integrates as ½∫ μ/(μ²−t²/4) dt = atanh(1/(2μ)), the thermal modular coefficient.
5. **Enclose all t at once.** Propose U and λ rounded to 10⁻¹⁴. Integer residuals of UᵀVU against I and UᵀBU against diag λ, including the covariance errors, sum to less than 10⁻⁵(1−max|λ|). In particular U is nonsingular. The inverse quadratic lies between the proposed diagonal comparison divided by 1±10⁻⁵. Integrate each diagonal inverse by ln(1+λ)/λ, with value 1 at zero. The logarithm uses 48 correctly rounded decimal digits on exact inputs. Nonzero |λ|≥10⁻¹⁴ and each integrated factor exceeds ½, so the 10⁻²⁵ slack in the sum is conservative. Every table entry including its printed rounding is enclosed within .000110. Additional sampling, preparation and geometric errors need their own budgets.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.compact_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.compact_action"
~~~
