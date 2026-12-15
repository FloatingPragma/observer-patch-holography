# Two electric probes see different first lines on one released pair

**The first resolved transition changes by a factor of 26.79. Both electric comparisons recover 1/108.** A sharply prepared charge return predicts the size of a delayed response to an independently applied circulation. A control changing only the drive fails that prediction.

[Calculated reports](charged_edge.json) · [Replay](charged_edge.py) · [Direct checks](test_charged_edge.py) · [Sharp calibration](pair_kick.md) · [Earlier short return](charged_action.md)

## 2a · The two readings

Use the [same two lowers and compensated exterior](pair_kick.md) at zero bias on Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Supply matched continuing records including waits. F is one A then B sweep. Number the path links from zero, with E in thirds in the forward direction.

* **Odd.** Holders 3031 and 3030 read X=E₅/3.
* **Even.** Holders 2964 and 2996 compare with 2991 and 2989 to read X=(E₁−E₉)/3−1.

Both X take values −1,0,1. These are distinct spatial profiles on one path. Reversing the path swaps the sign of each reflected electric reading. The tests use reflection parity, without assigning a travelling momentum in space.

Choose uniformly among all 66 sharp placements with their writes. At n and n+m sweeps on separate copies record the product of launch and terminal X. Call the means C(n), C(n+m), m=2048. There is no pulse or coherent launch in this calibration.

On new copies use the [timing comparison](cut_power.md) with outputs σ=±1 and maps (I+σzFᵐ)/2, at z=1,i. Supply the coherent bypass and phase spacing. At its output, before the first new A, apply an integer circulation +d or −d around loop 5, or around 1 and oppositely around 9 for the even question. Use d=9 and 18. [All three circuits](charged_edge.json) return entirely off the guide. Undo the circulation immediately after A. The pulsed links wait on A, so their electric changes commute with the exchanges. Expanding the field squares gives exp(∓iθX) up to a scalar, θ=6dχ. The closing paths and constant terms add only common phases on each trial. The earlier sharp increments predict χ=1/108.

At n sweeps including this first sweep record σ times terminal X. Take half the mean at +d minus half at −d, denoted R. Repeat with a single binary test of X=0 just before the pulse, leaving the two nonzero answers coherent. Keep both branches and call this difference D. A zero answer contributes no signed difference. In the placement basis the pulse difference multiplies each coherence by −i sin[θ(Xᵢ−Xⱼ)]. Thus D isolates two-unit jumps and S=R−D isolates one-unit jumps. No success probability divides any of these scores.

## First lines and a held response

Use radians per sweep modulo 2π. For centre Ω take the complex average of each score times exp(−inΩ) with n one plus the sum of eighteen independent uniform delays 0 through 65535. Use the **same n** in the weight for the shifted reading. This is a finite random delay schedule, evaluated by summing its characteristic function. Each driven hat below contains both z settings.

| Profile | Ω | First angle from returns | abs(Ĉ) | Predicted norm | Driven norm | Extra drive |
|---|---:|---:|---:|---:|---:|---:|
| Odd | .000863 | .000863205 | .00005822 | .00009003 | .00009003 | .00010592 |
| Even | .023126 | .023125505 | .00007245 | .00014389 | .00014389 | .00017389 |

On a resolved line read ω=Ω+arg[Ĉ_shift exp(−imΩ)/Ĉ]/m. Test the following equality at d=9 using θ=.5 from the sharp calibration.

    ‖ Ŝ / sin θ + 2 D̂ / sin(2θ) ‖₂ = |Ĉ_shift − Ĉ|.

Independently infer θ from cos θ=‖Ŝ(18)‖₂/(2‖Ŝ(9)‖₂) on 0<θ<π/2. This gives χ=.0092592593 on both profiles. The last column multiplies the applied phase by 1.25 while retaining the original normalization. Its dose test gives .0115740741. A drive gain error could reproduce this change. Discarding σ leaves the uniform mixture and removes every driven response.

**Why the prediction works.** Let F have multipliers exp(−iEⱼ). In this basis C(n)=tr(F⁻ⁿXFⁿX)/66 has positive weights |Xᵢⱼ|²/66 at ω=Eⱼ−Eᵢ. The difference of the unnormalized sign outputs has weights aᵢ/66 where aᵢ=Re(z exp(−imEᵢ)). The normalized combination on the left takes the first derivative at zero pulse exactly. For this transition its coefficient is i(aᵢ−aⱼ)|Xᵢⱼ|²/66. Taking the two-setting norm supplies |1−exp(imω)|, independently of a common bypass phase. The two hats therefore agree in magnitude for an isolated line, including its window factor. A degenerate transition with several different starting phases would require a separate check.

**Why these are first.** The two matchings and electric squares commute with reflection. In the complete calibrated spectrum, ordered by angle from zero, the closest pair (37,38) has opposite parities. The first thirteen positive separations all have opposite parities. The first allowed even pair (28,29) has equal parities. The respective matrix elements exceed .061 in magnitude. Each probe misses the other line. The [six-count cancellation](charged_action.md) at pitch π is a different interference test. Its zero cannot locate a spectral edge.

The numerical check finds residual norms below 10⁻¹², minimum multiplier separation above .000863 and all other signed gaps more than .000115 from each selected centre. Even allowing 10⁻⁹ total residual per normalized column, normality and disjoint disks account for all 66 lines, with column errors up to phase below .000002. This assumes the calibrated finite guide and reflection, including the exterior. The data alone could miss a line. The unwanted window factor is below (65536 sin(.000115/2))⁻¹⁸ < 4.3×10⁻¹¹. In each raw comparison the sum of absolute line coefficients is at most one by Cauchy–Schwarz on the two matrices in the trace. Unitary pulses and the unread binary projection do not increase the Hilbert–Schmidt norm.

Allow 10⁻⁸ absolute error per complex raw mean including implementation. With |Ĉ|>.000058 and ‖Ŝ(9)‖>.000023, the angle error is below 1.8×10⁻⁷ radians per sweep and the coefficient error below .00008. Indeed the return phase costs twice asin(1.01×10⁻⁸/.000058) divided by m. Each single-jump norm costs at most 2√2×10⁻⁸, giving cosine error below .0018. At exact θ=.5 the two sides of the norm check together cost below 1.3×10⁻⁷ including leakage. These are required precisions, without an achieved sample count.

**Scope for OW-23.** The measured thresholds concern transitions within a fixed two-charge stock on a finite guide. The multiple is selected by reflection, and the delays include up to 1,181,679 sweeps including the shifted comparison. These tests neither identify the lightest free charge nor establish a physical running coupling. A common price per stock, absolute time calibration and a conversion of the two profiles to physical inverse lengths remain separate questions.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$m.charged_edge"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_charged_edge"
~~~
