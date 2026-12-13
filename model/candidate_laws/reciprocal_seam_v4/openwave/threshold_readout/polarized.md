# Can a clock offset explain the unequal cross responses?

**No fixed shift of the readout by whole counts reconciles the two independent drives.** Over 256 sweeps, driving the inner cuts changes the outer reading by −.02761. Exchanging source and receiver gives +.05652. The opposite signs persist on every 256-sweep window at the simulated parameters.

A different comparison gives a reciprocal normalized response **−.14199** in both directions. It holds the occupation probabilities of the sweep modes fixed and reads the response conjugate to the action. Both changes matter. This second result uses a specified continuation between integer settings and a common phase reference.

[Ports and predictions](polarized.json) · [Calculation](polarized.py) · [Checks](test_polarized.py) · [Two simultaneous drives](dressing.md) · [Action convention](../../research/observer_clock/ACTION.md#1-the-coherent-action-from-the-material-service)

## Drive one set of cuts at a time

Use the [same six holders and preparation](dressing.md#a-source-and-a-receiver-on-the-same-guide), 14, 32, 35, 34, 73, 53. Two lowers move among four colours. Keep the held compensation and return paths. Each holder counts continuing records from release, including waits. Three counts make a sweep. The matchings visit cut 3, then 2 and 4, then 1 and 5. Use a fresh copy of the equal coherent launch on the 15 pairs for every stop and setting.

Write E for the five guide readings in thirds without the incident wave. The outer and inner profiles are

    A = (1,0,0,0,−1),      B = (0,1,0,−1,0).

For distinct X,Y from A,B, supply only u = ±Y. Use the [calibrated receiver](dressing.md#read-a-second-interaction) on the other cuts, measuring X·E from two means. Each sign bank gives the positive-profile cut first and the negative second, with the two reference ports and five stops of the earlier comparison. The four sign and cut settings are independent. Subtract the two drive means and halve the difference. There is no direct incident term on X. Both profiles have squared length two.

| Sweeps | Inner to outer | Outer to inner |
|---:|---:|---:|
| 0 | 0 | 0 |
| 1 | −.273974 | 0 |
| 2 | −.649212 | −.132151 |
| 4 | +.898410 | +.390553 |
| Mean 1…256 | −.027613 | +.056524 |
| Infinite average | −.033025 | +.050971 |

The [simultaneous-drive averages](dressing.md#averaging-the-clock-readings) differ from these. The scale contrast there includes finite changes of both drives. Here the drive amplitudes, incident powers and readout scales are matched. Keeping a mark of the initial positions would again give the uniform mixture and zero response in both directions.

**Delay control.** Before its own visit each cut reading commutes with every preceding gate of the sweep. After the visit all following gates preserve it. Both cuts in X are visited together. Thus a sharp X readout at any intermediate count equals the preceding or following sweep reading, as an operator pulled back to release. To check these intermediate stops read the terminal charges directly on separate copies. The calibrated phase receiver itself uses the ordinary quiet count after a sweep.

The [geometric-series bound](dressing.md#averaging-the-clock-readings) for N consecutive sweep readings is 5.553/N and 3.870/N respectively about the infinite averages. Consequently, even choosing separate fixed offsets for the two directions, the first mean is below −.0113 and the second above +.0358 for every 256-sweep window after release. Positive mixtures of such offsets obey the same bounds. This excludes a delay of the readout with a common release. Changing the drive history, the launch or the response kernel is a different test.

At absolute error 10⁻⁶ per port the [calibration budget](dressing.md#resolution-and-scope) allows .00031 per cut mean, hence .00062 per cross reading. This would resolve both signs. Window bounds use the nominal calibrated model and numerical spectra. The simulated frequencies are predictions.

## Which part of the response can come from a quadratic action?

For this section only extend the internal electric square to real drives u = aA+bB. The registered settings remain integer. Remove the common direct term χ‖u‖² per count while computing the induced response. Then each of the three generators receives

    a D_A + b D_B,       D_X = 2χ diag(X·E),       χ = 1/108.

Write w for the matrix of orthonormal eigenvectors wᵢ of the sweep U with multipliers λᵢ = exp(−iθᵢ). Near zero drive the multipliers are distinct, with numerical minimum spacing .01467 at zero. Follow each phase continuously. Put pᵢ = |⟨wᵢ,v⟩|² for the equal launch v. The infinite mean of the boundary reading X is Σ pᵢ ⟨wᵢ,X·E wᵢ⟩. Differentiate this **mean** in the drive Y, after taking the long average.

| Contribution at zero | Inner to outer | Outer to inner |
|---|---:|---:|
| Change in pᵢ alone | +.109581 | +.203961 |
| Change in boundary reading alone | −.137475 | −.141859 |
| Boundary reading, same launch v | −.027894 | +.062102 |
| Action-conjugate reading, same launch v | −.029103 | +.071709 |
| Fixed pᵢ and action-conjugate reading | −.141987 | −.141987 |

The inequality survives the zero-drive limit on this continuation. A scalar quadratic price in the same two coordinates has equal mixed derivatives. Most of the disagreement comes from launching the same v at every drive, which populates the changed modes differently.

On each branch the action-conjugate reading is ∂ₓθᵢ/(6χ). Differentiating the unitary inserts D_X throughout every visit. In the eigenvector the result is the integral of X·E over the three unit intervals divided by three. Even when all three boundary means agree, the integral need not equal those endpoint values.

With the same launch v, take that branch reading first and then average it with the weights at the chosen drive. Differentiation in Y includes Σ (∂ᵧpᵢ)(∂ₓθᵢ)/(6χ). The two directions still give opposite signs. Only the final row supplies **the same branch weights pᵢ(0)** as the drive changes and drops this term.

Define the local phase price per count, restoring the direct term,

    W(a,b) = χ‖u‖² + Σ pᵢ(0) [θᵢ(a,b)−θᵢ(0,0)]/3.

Its quadratic part is χ[‖u‖² + (a,b) K (a,b)ᵀ]. Mixed derivatives commute. In outer, inner order the computed induced matrix is

    K = Σ pᵢ(0) Hess θᵢ/(6χ)
      = [−.324502   −.141987]
        [−.141987   −.192272].

The coefficient of ab in W/χ is **2K_AB**. Since A·B = 0, the mixed derivative ∂ₐ∂ᵦW is 2χK_AB = **−.00262939 radians per count**. The predicted gain along (1,±1) is 1 + (K_AA + K_BB ± 2K_AB)/4 because ‖A±B‖² = 4. This gives **.799813 broad and .941800 fine**, checked independently by polarizing direct phase differences in those two directions.

This is a stationary coefficient of the prepared medium under the specified electric square. Observing it would require following the branch phases against the same calibrated reference across drives. For example, adding a common price f = χ sin(πa) sin(πb)/π² per count to the continuation multiplies each sweep by exp(−3if). It preserves terminal charge probabilities at every fixed setting and vanishes on the integer drives, yet shifts K_AB by 1/2. The integer data alone cannot determine the derivative. The stationary coefficient alone cannot predict the two independent integer responses.

### Calculation check

Write B = ∂ᵧU in the zero-drive eigenbasis and set Rᵢⱼ = Bᵢⱼ/(λⱼ−λᵢ) off diagonal and zero on the diagonal. The eigenvectors vary by wR in this phase convention. For c = w†v the derivative of the weights is −2 Re[conjugate(cᵢ)(Rc)ᵢ]. A boundary observable M in the same basis has diagonal derivatives (MR−RM)ᵢᵢ.

For A′ = ∂ₓU and C = ∂ₓ∂ᵧU, differentiating the eigenvalue equation twice gives

    λᵢ,xy = Cᵢᵢ + Σⱼ≠ᵢ (A′ᵢⱼ Bⱼᵢ + Bᵢⱼ A′ⱼᵢ)/(λᵢ−λⱼ),
    θᵢ,xy = i [λᵢ,xy/λᵢ − A′ᵢᵢ Bᵢᵢ/λᵢ²].

The calculation inserts both time orders in triangular block exponentials. The tests rebuild the sweep from [rank potentials](dressing.md#predict-the-response-without-either-wave) and use finite differences with tracked multipliers. No unwrapped absolute rest energy, intrinsic running or onset from a lightest excitation follows. A different interpolation between the same integer settings could give different derivatives.

## Replay

Level 1 release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The receipt pins the earlier ports and checks the geometry and calibrations. Omit `--mounted` for the deposited chart.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.polarized" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_polarized" "$p.test_dressing"
~~~
