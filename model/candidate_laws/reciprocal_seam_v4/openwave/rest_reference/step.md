# Does a charge pay for a change in its electric reading?

**At one unit of circulation the moving pulse loses .361707 and the field gains .361707. At sixteen units the pulse and the field both gain.** The same calculation predicts both outcomes. The phase difference between the two isolated sides gives the electric price only up to whole turns. The transfer amplitude at the crossing still depends on the full price. A [single visit](refraction.md) can distinguish the turns. Treating the measured kinetic phase as a real energy misses them.

[Terminal frequencies](step.json) · [Calculation](step.py) · [Checks](test_step.py) · [Collider replay](step.mjs) · [Proof for a weak step](ends.md) · [Bound for a strong step](clean.md)

## Which reports are compared?

Take release `20261203-electric-seams-v1`, Level 4, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The deposited Level 4 archive hashes to `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. It supplies the contacts and priorities. All launches and detector readings here are simulated follow-ups. The 200 holders listed in the receipt run from 4174 to 175 with the central link from 4927 to 4925. Enrol the 199 path links, leave all other contacts and face updates off, and hold the recorded exterior fixed. Each holder counts its own continuing records from release, including waits. There are five aligned counts per full sweep. Use fresh copies for each question at counts 0, 200 and 400. There is no location report during the intervening flight.

One lower moves among 199 identical colours. Each alternative includes the full electric writes. If its position is x, counted from 0, forward link j reads

    Eⱼ(x) = 4 · [x > j] − 2 + u · [j = 99]    in thirds.

The 68 held exterior stocks and the signed writes in the receipt close the charges. Close the added circulation u from 4925 through 4917, 4919, 4918, 4924 and back to 4927. The tests check every vertex and position. Only the middle link changes its square when the lower moves. It reads u−2 on the left and u+2 on the right. Its upper reading directly gives the right probability P. No successful-hit selection is made.

Use the [independent short-contact calibration](../threshold_readout/origin.md) in the same coefficient family, with [a check on 4927 and 4925](refraction.md). In the [ordered action](../transfer/calendar.md#the-action-and-the-detector) drop terms common to the alternatives of each trial. Write R for the right indicator and Sⱼ for the complete exchange on link j. Each active matching M contributes

    H_M = f R + g Σⱼ∈M (I − Sⱼ),    g = π/4,    f = ((u+2)² − (u−2)²)/108 = 2u/27.
    L_M = i(ψ†ψ̇ − ψ̇†ψ)/2 − ψ†H_M ψ,    h = 5f.

The first-order variation gives the joint exponential exp(−i H_M) for the count. The field acts even during waits. The joint exponential at the step differs from a hop followed by a separate electric phase. A relative electric gain in radians per **sweep** is h ΔP. Multiply this by 6/5 for the [registered bridge work convention](../../SPEC.md#the-local-comparison). None of these numbers is a measurement in joules.

For reproducibility use the two supplied coherent inputs p = 1.10 and .81. In the balanced alternating chart the amplitude on j is proportional to

    exp(ipj − (j−48)²/256) √(1 + d (−1)ʲ),    d = sin p / √(cot²g + sin²p)

within 32 places of 48, zero elsewhere. Apply the inverse [balanced calendar prefix](../transfer/calendar.md#match-the-clocks-then-reorder-the-visits) and normalize. This uses the same preparation for each voltage. The resulting support is 11–84. The finite pulse has a spread of wave numbers. We assume coherent preparation on the alternatives including the appropriate circulation, with no surviving mark of the location. Preparation is separate from the 400 flight counts.

## A kinetic comparison made only at the stops

With the bridge omitted keep the native waits and visit times. Let B₀ = B_L ⊕ B_R be the resulting balanced sweep. The [isolated wing angles](../threshold_readout/extent.md) in either group of 100 are

    θⱼ = π/2 − 2 asin(cos(πj/100)/√2),     j = 0,…,99.

Use these in [0,π) as the kinetic calibration K of B₀ = exp(−iK). The uniform line fixes the zero. This choice of phase branch is a calibrated detector convention. It is tested by comparison to the electric step.

On one set of copies read the location. On others distinguish only the wing, leaving all positions within it coherent. In each wing ℓ compare m disconnected sweeps with parking for the same duration. The common electric price on that wing cancels. With balanced arms and erased path marks read plus and quarter-turn ports. Their **joint** probabilities with the wing report are (Mℓ + Re zℓₘ)/2 and (Mℓ + Im zℓₘ)/2, with Mℓ the wing frequency and zℓₘ = ⟨ψℓ,Bℓᵐ ψℓ⟩ using the unnormalized component. There is no phase comparison across wings. These coherent controls and their extra counts are apparatus assumptions.

For m = 1,…,18 the coefficients below give the kinetic mean in each wing as

    π Mℓ/2 − Σₘ wₘ Im(iᵐ zℓₘ).

The truncation on the sum of the two wings is at most .000001562 per stop. The receipt distinguishes `inferred_gain` calculated from the ports from `kinetic_gain` using the full calibrated angles. They differ by less than .00000313. If each port and wing probability has absolute error ε, the two-stop kinetic error grows by at most 4(π/2 + 3 · 3.496) ε since Σ|wₘ| < 3.496. Add 2|h| ε for the two electric readings and account separately for uncertainty in the independent price calibration. With exact calibration, ε = .00001 suffices to resolve the strong excess. It would not resolve a residual of order 10⁻⁸.

## A prediction from the observed positions

Let U denote the full sweep. With only the bridge exchange removed the sweep is B = B_L ⊕ exp(−ih) B_R. Write b = Arg exp(ih), with |b| < π. The lifted angles of B corresponding to K+bR differ from s = (π+b)/2 by at most (π+|b|)/2. Call that difference δ, and put q = sin²(δ/2). For |δ| < π,

    δ = sin δ · asin(√q) / √(q(1−q)) = sin δ Σₖ≥₀ cₖ qᵏ,
    c₀ = 1,    cₖ₊₁ = cₖ (2k+2)/(2k+3).

The ratio at zero is defined by continuity. Differentiating the ratio gives 2q(1−q)F′ + (1−2q)F = 1, hence the recurrence. Keep the first n terms and expand as Σₘ wₘ sin(mδ) by multiplying each sine by (1−cos δ)/2 at each step. Since cₖ decreases and q ≤ ρ = (1+sin(|b|/2))/2, the remaining error is at most cₙ ρⁿ/(1−ρ). The detector above uses b = 0 for each wing.

For each m find the places from which a sequence of m sweeps could touch the bridge visit, and the places reachable from it. Follow the actual matching order backward and forward, allowing a stay or a transfer. Let pₜₘ and rₜₘ be the two summed location probabilities in these sets at stop t. The difference Uᵐ − Bᵐ has columns and rows supported on those respective sets, by expanding across the first changed visit. Its norm is at most two. Its expectation therefore has modulus at most 2√(pₜₘ rₜₘ). Every power of U has unchanged expectation between any two undisturbed stops separated by full sweeps. Applying the sine approximation to B at those stops gives

    |Δ⟨K⟩ + b ΔP| ≤ 2 cₙ ρⁿ/(1−ρ) + Σₘ |wₘ| Σₜ∈{0,T} 2√(pₜₘ rₜₘ).

This is a finite implication from the terminal location records, the schedule and the action. For uncertain probabilities use upper bounds in the square roots. It assumes no conserved real energy. The same inequality says that the **unfolded** mismatch Δ⟨K⟩ + h ΔP lies close to (h−b) ΔP when the two sets have small weight. The number of whole turns must be multiplied by the transmission probability. No failed attempt is dropped.

## Results and controls

At p = 1.10 and count 400, the last column bounds the absolute **folded** residual from the location reports alone, with n = 18 and ideal frequencies. Gains below use the calibrated angles.

| u | Right frequency | Kinetic gain | Electric gain | Sum | Folded bound |
|---:|---:|---:|---:|---:|---:|
| 0 | .999929 | −.00000001 | 0 | −.00000001 | .000017 |
| 1 | .976609 | −.361707 | .361707 | −.00000002 | .000099 |
| −1 | .986730 | .365456 | −.365456 | −.00000008 | .000092 |
| 2 | .787852 | −.583600 | .583594 | −.00000650 | .007165 |
| 3 | .004333 | −.004817 | .004815 | −.00000263 | .014699 |
| 16 | .991567 | .354246 | 5.875950 | 6.230196 | .000084 |
| 17 | .963882 | −.012637 | 6.068887 | 6.056250 | .000018 |
| 34 | .803209 | −.021062 | 10.114486 | 10.093424 | .000018 |

At count 200 the u = 1 mismatch is −.020701 and even the zero-step mismatch is −.030427. The isolated-wing instrument omits the active crossing while much of the pulse is still near it. At count 400 and u = 2, changing p to .81 lowers the right frequency to .003193. A threshold in this reading depends on the incident preparation.

## Which work is still missing?

An independent check sums the change in H_M every time the matching switches. Each active interval preserves its own mean. Thus with the same first matching A used at both stops this sum equals

    Δ⟨g Σⱼ∈A (I − Sⱼ)⟩ + f ΔP.

Each term can be inferred from separate odd-sign and sharp electric frequencies. The calculation uses the switched generators, in phase units per **count**. For p = 1.10 it gives .023791 at u = 1 and 2.063063 at u = 34. These differ from the kinetic-plus-electric mismatch divided by five. The end detectors ask different questions. The work delivered by an independent scheduling apparatus was never measured.

The [end comparison](ends.md) excludes an exact common kinetic price with only interior changes even at weak bias. The [empty-centre test](clean.md) excludes any kinetic width of one turn plus a correction vanishing away from a 24-place guard at strong bias. Neither result weighs the original lower against a vacuum or proves that a law change is needed. The inertial response, a relative rest line and a work reference still require a common physical identification before using them on the [two candidate nines](../row_15/README.md).

## Replay

From the RER root run

```sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference.step
node model/candidate_laws/reciprocal_seam_v4/openwave/rest_reference/step.mjs ../large-defect-collider
```

Add `--mounted` to the Python command to check the original archive. The JavaScript check uses the pinned Collider WebAssembly electric columns and the enrolled sphere wiring. It reconstructs the ordered visits and analyser ports independently using the priorities in the receipt. It runs no website or continuous-repair pilot.
