# Can an additive sweep generator follow a bridge as it opens?

**A continuous extension fails for one precise interpolation.** Two isolated triples can return with the same phase even though their additive generators differ by a full turn. A bridge mixes the two preparations. At that coincidence, every generator of the joined sweep must differ from the additive one by a finite amount, however weak the bridge. The coincidence occurs at a **mathematical** duration near .972903. On the registered unit clock a terminal sign measurement resolves the mixing, **away** from the coincidence.

[Calculation](resonant_bridge.py) · [Frequencies](resonant_bridge.json) · [Interval and detector checks](test_resonant_bridge.py) · [Unit-clock comparison](local_join.py)

## A comparison on the registered clock

Take the first six holders of the [fragment guide](../row_13/fragment_meter.md), from 1557806156 to 1557804864. The addresses and priorities come from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a simulated new preparation. Number the seats 0 through 5. Supply vacancy, lower, upper, upper, lower, vacancy. On directed links (4,5), (4,3), (1,0), (1,2), (2,3) start with writes (0,−3,0,−3,0) in thirds of e, hence exterior (0,0,−3,−3,0). All writes evolve with their labels.

Both hubs first visit their outer neighbours, then their inner neighbours. On the third continuing count the two inner holders meet. The isolated control keeps the electric wait at this count. Each half has the local settings of [panel 00](../rest_reference/charge_lift.json) **with an extra wait**. Its six lines must be recalculated. Use the lowest even line L and highest odd line H, under interchange of upper and vacancy, in the phase interval [0,2π). Fix their phases by requiring positive amplitude on the initial local word. Prepare either product X = L⊗L or Y = H⊗H, or (X + zY)/√2. Both products have the same inventory and even combined parity. These coherent preparations, the bypass control and the sign meter are supplied.

At count 3 holders 1557806147 and 1557806144 read the odd outcome of exchanging their contents, including the link write. Use all trials.

| Relative amplitude z | 1 | −1 | i | −i |
|---|---:|---:|---:|---:|
| Odd probability | .30321055 | .30320156 | .30318565 | .30322646 |
| Record which product was supplied | .30320606 | .30320606 | .30320606 | .30320606 |

The norm of the two opposite-setting differences is .00004178456. With total error 10⁻⁶ per frequency, its error is at most 2√2 × 10⁻⁶. The bridge identity below predicts a transition probability from Y to X equal to half the squared norm, above 7.5 × 10⁻¹⁰. A separate supplied whole-guide projection gives 8.72975 × 10⁻¹⁰ in the calculation. The sign comparison is easier to resolve. The isolated control still has a sign fringe but has zero transition. The inference uses the calibrated bridge action.

## Why this signal measures the mixing term

For analysis only, multiply all three visit durations by d and the last exchange generator (π/4)(I − S) by r. Keep its electric term unchanged. U(r) denotes this sweep at fixed d. Both settings equal one on the registered run. At r = 0 the product lines return with phases exp(−2iθ_L) and exp(−2iθ_H). The local θ are radians per three-count sweep.

Write a_j = ⟨L|1(inner label j)|H⟩. Opposite parity gives a_lower = 0 and a_upper = −a_vacancy. Swapping unequal labels leaves the product inventory, so the bridge swap element is

    b = ⟨X|S|Y⟩ = sum_j a_j² = 2 a_upper².

Put t = πdr/4. Relative to the electric wait, a matching pair stays fixed. Two different neutral labels have equal electric price and stay amplitude exp(−it) cos t. With one lower the stay amplitude depends only on the two bridge labels, since the initial bridge write vanishes and all other link prices cancel. Its contribution contains a_lower and vanishes. Therefore

    ⟨X|U(r)|Y⟩ = exp(−2iθ_H) b i exp(−it) sin t.

Likewise the bridge evolution on two neutral labels commutes with S. Terms with one lower in the pulled-back S again contribute only a stay term times a_lower. Thus |⟨X|U(r)† S U(r)|Y⟩| = |b|, the fringe norm. The tests check both identities in the full 90-word space, including transfers which change the inventory of each half.

## A finite obstruction at a phase coincidence

For d = .97290280 and .97290282 the computed θ_H − θ_L − π is respectively below −3 × 10⁻⁸ and above 3 × 10⁻⁸. The enclosure below gives an intermediate d with exact equality and |b| > .00004. Fix that d. Then U(0) has equal eigenvalues on X and Y. Require a Hermitian K₀ giving the **additive product eigenvalues** on these vectors at isolation. The difference Δ is 2π on the short local lifts. Even adding arbitrary whole turns to the local lines gives Δ = 2π + 4π(n_H − n_L) when both copies use the same convention.

For any Hermitian Kᵣ commuting with U(r), put W = U(r) − U(0). The XY element of [U(0),Kᵣ] vanishes by the phase coincidence. Hence

    0 = Δ ⟨X|W|Y⟩ + ⟨X|[W,Kᵣ − K₀]|Y⟩.
    |Δ| |b sin t| ≤ 2 ‖W‖ ‖Kᵣ − K₀‖.

The integral bound on a difference of unitary exponentials gives ‖W‖ ≤ 2t for r > 0 since ‖I − S‖ = 2. As r decreases to zero the lower limit on the correction exceeds .0000628 radians per sweep. Every Hermitian generator satisfying exp(−iKᵣ) = U(r) commutes with U(r). Continuity already fails, without assuming a differentiable logarithm.

This argument needs additive eigenvectors, beyond two means. Independent branch choices for the halves can remove this particular gap. At d = 1 the half detuning is +.08670109, so this proof does not exclude a continuous choice at the native duration alone. No fractional clock or tunable bridge is inferred. The comparison supplies no absolute energy zero, rest mass or breakup price.

## Checking the small bracket

The test evaluates the local rotations with outward intervals at both endpoints and at one. Each proposed normalized ray has squared norm within 10⁻¹¹ of one and complex residual below 10⁻¹¹ per component. For a unitary the normalized residual bounds the distance to an eigenvalue. The six discs of radius 3 × 10⁻¹¹ are disjoint, so each contains one line and the phase errors are below 10⁻¹⁰. L and H have chord gaps above .74. Projecting the residual on the other five eigenvectors bounds each ray error up to phase by 10⁻⁹. The parity checks fix the respective signs since the local complement commutes with the sweep and the lines are simple. The resulting allowance 10⁻⁷ on |b| is conservative.

The sum of the three generator norms is at most π + 3/6 < 3.65. Hence the local unitary derivative has norm below 3.65. No line crosses another or the phase cut over 2 × 10⁻⁸ in d. In a phase convention with derivative orthogonal to the ray, differentiating its eigenvalue equation bounds the ray speed by 3.65/.74. Four local factors enter b. Thus |b| changes by at most 4(3.65/.74) × 2 × 10⁻⁸, leaving the indicated lower bound throughout the bracket.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.resonant_bridge"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_resonant_bridge"
~~~
