# Does a distant seam see the final charge or its exposure?

13 December 2026 · [Test design](PLAN.md) · [Calculation](first.py) · [Reports](first.json) · [Independent quadrature](test_first.py)

**The final charge fraction does not suffice.** For one proposed joint comparison a lower at 10 reaches 11 with probability .498992. At 0–3 the mean changes by −.012516. Applying that final current before a whole separate field comparison would give −.034413. Each owner reads the opposite of its partner. The same calibration gives a second result for a coherent strict opening.

This is a simulated follow-up on the complete Level 1 field chart of observer 0, release `20261203-electric-seams-v1`, seed 2026120113, mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. It tests a proposed extension to the [registered release](../../SPEC.md). The chart, matched tick, coherent displacement and parent c4 and c5 conventions are supplied.

## What the observers do

Use the [prior receiver](../../research/observer_clock/RECEIVER.md) at 0–3. At the first contact only 10–11 exchanges. The second contact at 10–13 has yet to act. Use the full field step across all 105 seams. Set electric means E(10,36)=−3 and E(36,39)=E(36,74)=−1 in thirds, all others zero. These differences supply the charge of a lower at 10 and one colour each at 36, 39 and 74. Hold other exterior charges at zero. Magnetic means vanish. In two controls add a positive or negative unit face circulation on face 0, oriented so E(10,11) changes by μ = +1 or −1. Neither changes any divergence.

* **Sharp.** Put the lower at 10 and the neutral upper at 11. This is the unshifted word. In the exchanged word the lower is at 11 and E(10,11) gains J = 3.
* **Strict.** Start with a double at 10 and vacancy at 11. Either collar in the [primary comparison](../../../reciprocal_seam/electric.py) gives the normalized difference of the two words, each with its own field. No record distinguishes them before the terminal test. The plus combination and the shifted word give controls.
* **Readout.** At the end of one matched record read the lower address and the signed electric mean from 0 to 3 on matched copies. Subtract the field-only run with the same initial preparation, including its actual charge alternatives. A separate subtraction against the unshifted lower held at 10 includes the initial opening as well. No observer measures a point inside a tick.

| μ | Sharp lower at 11 | Sharp change at 0–3 | Strict lower at 11 | Strict change at 0–3 |
|---:|---:|---:|---:|---:|
| −1 | .49925919 | −.01251962 | .50880387 | −.00022103 |
| 0 | .49899172 | −.01251574 | .52639744 | −.00066289 |
| +1 | .49845713 | −.01250799 | .54394857 | −.00110414 |

These changes use the same initial preparation in each parked run. At μ=0 the parked strict mean is −1/29 and the held lower gives zero. Thus the strict change relative to the held lower is **−.0351456532**. Copying the weak word and ignoring the copy would average the two sharp arms. It gives .5 and zero change. The plus combination reverses the strict change. A probability error below .0004 per arm resolves the sharp response to reversing the drive. The reports are ensemble predictions.

## Derivation from the earlier calibration

Let K denote the [electric response](../../research/observer_clock/ACTION.md) measured with zero initial magnetic mean. In the parent convention K=h² C A⁻¹ Cᵀ for seam by face incidence C, diagonal face areas A and h=1/3. The registered electric coefficient is χ=h/(2κ)=1/108. For the [c5 oscillator vacuum](../../../reciprocal_seam/openwave/row_04/quantum_flight/PROOF.md), the electric covariance in a fixed charge sector is

    Σ = sqrt(K (I−K/4)⁻¹) / (4χ).

Indeed for an eigenvalue k>0 of A⁻¹ᐟ² Cᵀ C A⁻¹ᐟ² and its unit eigenvector v, use U=C A⁻¹ᐟ²v and ν²=k(1−h²k/4). The canonical momentum in the annihilation operator is p−hkx/2. Thus U contributes κ U Uᵀ/(2ν) while K has eigenvalue h²k on this direction. The null space has zero variance at fixed central readings. A coherent displacement changes the mean alone. Reconstructing K from electric reports and comparing with direct mode summation gives variance 5.27910048099 on 10–11 and zero on the bridge 0–16.

For each unshifted electric value x on 10–11 pair the two words with values x and x+J. Translation preserves the magnetic flux. On that pair the electric and exchange factor has generator

    H(x) = χ diag(x²,(x+J)²) + g [[1,−1],[−1,1]],    g=π/4.

It replaces the active electric cost once. All other electric terms remain in the full step and the magnetic factor follows the joint pulse. Write d=χJ(x+J/2), w²=g²+d². After removing the scalar trace part the square is w²I. Thus the change p(t)−p(0) in the shifted-word probability within the exponential is b sin²(tw)/w² for b=g² on the sharp preparation, −g² on the other sharp preparation, gd on the strict difference and −gd on the plus control. Average over x with mean μ and variance Σ on this link. The integrated change uses b(1−sin(2w)/(2w))/(2w²). Denote this average over t in [0,1] and x by D.

The magnetic read term accumulates −h A⁻¹Cᵀ times the integral of the electric expectation. The exchange is a pure electric translation controlled by the two labels, hence it commutes with the magnetic readings. Relative to parking the exchange, only the active link's mean changes during this factor, by J times the change of the shifted probability. The magnetic factor then adds hCB′ to the electric field. At a distinct seam j the change is therefore

    Δ⟨E′⟩ⱼ = −Kⱼₛ J D,    s=10–11,    K[0–3,s]=2/87.

This is a derivative of the joint operation. The integral parameter requires no separately calibrated internal clock. Directly, i U† ∂ₓU/(2χ) integrates the conjugated diagonal electric readings for U=exp(−iH(x)). The [matrix calculation](first.py) uses this derivative with 28 normal quadrature nodes, and the analytic expression with 48. The [test](test_first.py) also integrates the propagator at 12 ordinary quadrature times and adaptively across ±10 standard deviations. The omitted probability mass is below 2 × 10⁻²³. Checks use absolute numerical tolerances of 3 × 10⁻¹⁴ for the derivative comparison and 10⁻¹² for the further integral.

## Controls on the intervention order

At μ=0 the sharp D is .18147821. Switching the field first and then acting locally leaves the distant reading unchanged. Applying the exchange alone first gives probability 1/2 and an ensuing signal −1/29. The earlier stopped release at a sharp mean field followed by the separate field step gives −.03446194. Applying the joint experiment's final population as a sharp mixture before a separate whole field step gives −.03441322. These controls have different orders or preparations. Only the joint experiment lets the electric price and exchange act in the same exponential, with the magnetic factor retained.

The first-count test establishes the response of this particular operation. Later contacts need the outgoing correlations with the field. Replacing them with new independent Gaussian draws would be another experiment. This comparison does not measure running coupling or determine a physical clock rate.

Run from RER with the saved [impulse bank](../../research/observer_clock/action.json).

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.joint_field.first --mounted
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/joint_field/test_first.py
