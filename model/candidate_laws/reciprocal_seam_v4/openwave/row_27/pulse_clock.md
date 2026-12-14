# A phase change at 480 that 291 can predict locally

**The same four frequencies give opposite answers before and after checking the sender.** At 480, changing the preparation reverses one of four phases. No single shift of the signal explains those four changes. A separate reading at 291 predicts the reversal and all four remote amplitudes. After that comparison there is no resolved extra delay. Moving the receiver's stop by one sweep recovers that sweep.

[Terminal rates](pulse_clock.json) · [Simulation and decoder](pulse_clock.py) · [Independent checks](test_pulse_clock.py) · [Regional source readings](../row_26/regional.md)

## 2a · A signed message on the same releases

Simulate [291–290–481–483–480](../row_26/shared_relays.md) at Level 4, seed 2026120113, release `20261203-electric-seams-v1`. The receipt includes the manifest digest and pins the regional comparison. Use its reference, matched and uniform preparations. The matched blend has uniform fraction .24384191 and preserves the total conditional cost while redistributing it. The uniform preparation changes that total.

291 applies the [single-address port](port_pulse.md) with either sign of π/6 on one colour ray. On independent copies, **either** 291 **or** 480 asks whether the same transported ray is present after n complete sweeps. Record every answer. A sweep here means two continuing local records, A followed by B from the aligned release, including waits. The alignment, port address and analyser are supplied. Common rotation invariance lets the simulation name the ray colour zero. The tests separately use the complex native ray and direct sweep powers.

Take plus hit rate minus minus hit rate. The first nonzero distant contrast occurs at four counts on all three preparations, respectively −.0262712, −.0133054 and +.0096154. Keep the later reports to test timing independently of the first strength. Use n = 0 through 767, with stop 768 for the offset control. These are probabilities of the simulated trials. The sensitivity below states required rate precision, without claiming sampled error that small.

## 1 → 2a · Predict the distant response before using it

Write P and Q for the two local ray tests and J for reversal of holder order. A visits the first and third links and B visits the second and fourth. The common electric phase cancels. Thus JAJ = B, A commutes with Q, and

    W = JA,    W² = BA = T,    W†PW = Q.

J is used only to prove an identity. Nobody applies a reversal to the guide. For either receiver E, the signed rate is

    tr(E Tⁿ X T⁻ⁿ),     X = i[P,ρ].

Here 2 sin(π/6) = 1. In a basis of W, each term with eigenvalue ratio σ contributes a factor (σ²)ⁿ. Changing the receiver from P to Q multiplies that term by σ. If every term at one frequency has the same square root, the **entire complex coefficient** at 480 is that root times the coefficient at 291. This holds for arbitrary X on the guide. A frequency with both roots would need an additional comparison.

Use the following four lines, selected in exploratory analysis. The frequency bank and transfer factors use the guide alone. No distant gain is fitted. At each line the root is −exp(iω/2). The table gives the imaginary parts at 291 in units of 10⁻³. The real parts are below 10⁻¹⁰ in the replay. Dividing the distant coefficient by the predicted root recovers the local coefficient within 10⁻¹⁰.

| ω in radians per sweep | Reference | Matched | Uniform |
|---:|---:|---:|---:|
| .29540732 | −.296465 | −.585152 | −.724814 |
| 2.28332567 | −1.197274 | +1.080058 | +1.009846 |
| .56736612 | −.751584 | −.975300 | −1.330867 |
| 2.01136687 | −2.827952 | −8.165007 | −2.736183 |

## Two tests with different conclusions

At 480 alone let r be the four complex coefficient ratios to the reference. A single extra delay d with independent positive gains and a common phase would give rⱼ = gⱼ exp(iφ − iωⱼd). The phase of r₁r₂ conjugate(r₃r₄) must vanish. Indeed the two sums of frequencies are identical. In ascending order of W phases, indexed from zero, the two paths of **spectral indices** are 3 → 13 → 8 and 3 → 14 → 8. Taking the indicated principal positive sweep frequencies gives the same winding on each path. The measured combination has phase π on both changed preparations. This rejects even fractional d on these branches. Independent frequency-dependent phases or independently shifted aliases need not obey the test.

Now form Hⱼ = distant coefficient divided by the predicted root and the measured local coefficient. Use the phase of H₂/H₃ relative to the reference. Dividing by ω₂−ω₃ = 1.71595956 reads an **advance of the sampled stop** in sweeps, with a physical delay taking the opposite sign. The nominal reading is zero for either change. Retaining local stops and reading 480 at n+1 instead multiplies its coefficients by exp(iω) and returns +1 for the shifted trial against the unshifted reference. This is a two-line phase comparison modulo 2π/(ω₂−ω₃), with the principal interpretation inside about ±1.83 sweeps.

### Resolution and limits

The source calibration here is numerical. Use all 232 distinct sweep frequencies of the operator on five holders, including silent ones. For the matrix with columns exp(iωn), take the four indicated rows of its left inverse from the normal equations. The maximum row norm times √768 is below 1.4. The tests also check the resulting transfer directly on the full operator in an independent basis of T. That numerical check groups coincident gaps at 13 decimal places.

Allow 10⁻⁶ absolute error per hit rate, including preparation errors, plus receipt rounding. If every true frequency lies within 10⁻¹¹ radians per sweep of its calibrated value with the same grouping, the extra signed-rate error is at most 16·768·10⁻¹¹. Indeed the signed rate is bounded by one at every stop, so averaging its square over all n bounds the sum of squared coefficient magnitudes by one. Their absolute sum is below √232 < 16. The resulting complex coefficient error is below 3.1·10⁻⁶. For the first test the eight phase errors sum to less than .085 radian by the disk bound arcsin(error / magnitude). For the second test the eight magnitudes exceed .00075 and the timing uncertainty is below .020 sweep on the stated branch. Additional line splitting, clock drift or other spectral content require a new budget. The all-delay cancellation uses the exact shared path identity.

**2b · Consensus spacetime remains open.** These are material responses read on aligned local records. The predicted transfer follows from the alternating contacts and the chosen analysers. It neither identifies a freely travelling light ray nor calibrates the proper duration of a sweep. A common lapse change, a bearing change, or a delay shared by both local and remote comparisons could escape this instrument. No optical area or gravitational redshift follows from the phase reversal.

From the repository root run `.venv/bin/python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.pulse_clock` for the rates and `.venv/bin/python -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_27.test_pulse_clock` for the controls.
