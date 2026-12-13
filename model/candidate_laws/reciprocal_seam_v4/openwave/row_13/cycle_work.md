# Does paying the measured switching work restore a permanent price advantage?

**The reversal survives.** Even after subtracting the net work of switching contacts on both sides, column 6 of the four-pass release costs less on average than every fixed independent division through sweep 1,220 at the twenty-sweep checkpoints. From sweep 1,240 through 2,000 it costs more than a feasible independent pair. Adding the signed work gives the same verdict. This tests a proposed correction to an integrated visit cost. A conserved energy of separation remains open.

[Observer records](cycle_work.json) · [Calculation](cycle_work.py) · [Checks](test_cycle_work.py) · [Independent controls](test_cycle_reference.py) · [Original comparison](late_cost.md)

## Measure the work two ways

Repeat the [same 8,000-count experiment](late_cost.md) from 1557806156 to 1557806862. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` provides the wiring and priorities. This simulated follow-up retains the signed ten, two vacancies, zero exterior, parked faces and electric writes. The holders align four continuing counts including waits. Use independent copies for every terminal question. No report interrupts the free run.

Write E for the mean of the eleven squared electric cuts in thirds divided by 108. At each of the four visits choose one active link uniformly. Let pⱼ be the frequency of its odd exchange sign including the write. The numbers of choices mⱼ are 3, 4, 3, 1. The [active generator](../../SPEC.md#switching-contacts) then has mean

    Hⱼ = E + (π/2) mⱼ pⱼ.

One continuing record is the time unit. All prices below are in angular units. Multiply by six for the specification's bridge work units. The following work means a change of that active generator. No independently identified battery is assumed.

1. In each block of twenty sweeps choose a sweep uniformly. On separate launches read pⱼ before and after the chosen visit, giving the two columns of each entry of `signs`. Each visit preserves Hⱼ through its own exposure. Summing the predicted changes gives ΔE = 20(π/2) Σ mⱼ (pⱼ,before − pⱼ,after).
2. At each block boundary, on fresh copies accept with probability ΣF²/244 on the eleven sharp cuts. The [full layout check](../row_15/test_turn_mirror.py) gives maximum 244. On another copy ask the odd sign on a uniformly chosen link of the next first matching A, numbered 8, 4 and 0. The two probabilities are `ends`. The first times 244/108 measures E directly.

Sum the changes when switching to the next active generator, **including the final switch back to A**. Conservation within visits gives

    W = ΔH_A = ΔE + (3π/2) Δp_A.

For an independent reconstruction sum the after-to-next-before sign differences. In the last switch use the following sweep's first sign. Its average differs from the current block's first sign by the endpoint difference divided by twenty. In the simulation the electric prediction agrees with the direct measurement within 2 × 10⁻⁹ on each block. One [single reconnection](../row_15/switch_signed.md) identifies exactly which exchange can reverse the sign.

| Sweeps | Electric change | Net work | Mean visit sum per sweep |
|---|---:|---:|---:|
| 1–20 | +.004863 | −.004023 | 2.674194 |
| 1–1,220 | +.063348 | +.439396 | 3.478684 |
| 1–1,240 | +.060606 | +.431247 | 3.491762 |
| 1–2,000 | +.098593 | +.704764 | 3.989175 |

Of 100 consecutive twenty-sweep blocks, 53 gain active price and 47 lose it. In **46** the electric change points the other way. For example sweeps 401–420 give +.007185 electric change and −.047538 work. The sum of absolute block changes is 2.444163. It depends on how the blocks are chosen and differs from the signed work.

Allow absolute error ε = 10⁻⁶ per reported probability including propagation, rounding and calibration. Direct endpoint errors cost at most 2(244/108)ε in ΔE and 2(244/108 + 3π/2)ε in W. Both preserve all block signs. Inferring ΔE from the signs alone costs up to 220πε per block. The very close simulation agreement does not presume this level of laboratory resolution.

## Compare uninterrupted releases with the same correction

Let Dᵢ be the measured sum of the four visit means during sweep i. For a fixed choice −1 ≤ t ≤ 1 test

    Cₙ(t) = (Σᵢ₌₁…ₙ Dᵢ + t W₀→ₙ) / n.

In particular t = −1 deducts work into the guide. This is a test of an explicit proposal. The visit sum is a response to varying the duration of every contact. No conservation theorem identifies it with energy. Keep the same convention on the joined and independent runs.

* On column 6, use the [four measured contributions](late_cost.json) with combined error .000128 per average, and the endpoint correction with error below .000014/n. An upper bound valid for either sign and all intermediate choices is the mean plus .000128 plus (|W|+.000014)/n.
* For each [independent division](continuous_split.md) suppress the dividing exchange throughout, retaining the electric wait. On the four noncentral divisions each uncorrected four-sweep block costs more than 3.52. The positive active generators are bounded by 244/108 + 4π/2 < 8.55. Thus every corrected prefix costs more than 3.52 − 8.55/n. At all 61 checkpoints through 1,220, the joined upper bound plus 8.55/n stays below 3.487.
* For the central division let U be one isolated half's sweep, D its pulled-back visit sum, A its first generator. Form B = Σⱼ₌₀…₁₉ U⁻ʲ D Uʲ and V = U²⁰. For n = 20m the corrected operator is

      [Σⱼ₌₀…ₘ₋₁ V⁻ʲ B Vʲ + t (V⁻ᵐ A Vᵐ − A)] / n.

  Factor this operator minus its proposed floor for each half at t = ±1. The [244 matrix checks](test_cycle_reference.py) allow .0001 operator error per full side mean, including row residual below 10⁻⁸. Convexity gives the same floor between the two signs. The side bounds add for arbitrary mixtures or entanglement across this fixed division. No side is reset.

| End sweeps, every twenty | Joined upper | Independent 6 + 6 lower |
|---|---:|---:|
| 20 | 2.675 | 3.4698 |
| 40–1,200 | 3.467 | 3.4797 |
| 1,220 | 3.4792 | 3.4811 |

From 1,240 to 2,000 every joined mean stays above **3.4847** even after deducting .000128 and the entire 8.55/n allowance. The [stationary independent pair](continuous_split.md#a-feasible-stationary-comparison) costs less than 3.482 and has zero net work on every complete sweep. Thus any correction that is just the change of a fixed endpoint observable with range at most 8.55 fails here too, provided the stationary control returns that observable to its original mean.

These are cumulative comparisons at specified checkpoints. They show neither a breakup time nor a contradiction with the [persistent phase readings](double_port.md). The finite bound uses this fixed inventory and guide. It does not extend to [unrestricted trees and waits](../../research/switch_work/README.md).

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.cycle_work" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_cycle_work" "$p.test_cycle_reference"
~~~

Omit `--mounted` for the deposited wiring.
