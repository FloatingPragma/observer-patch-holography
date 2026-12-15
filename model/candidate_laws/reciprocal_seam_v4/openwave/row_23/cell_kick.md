# A measured pitch transfer through zero

**Two local charge measurements predict the same signed pitch change on either side of zero and across it.** On the selected outgoing branch the current reverses in the crossing case. Treating the measured price gradient as the entire real impulse then selects envelope momentum k over the signed carrier. A transfer measured modulo a turn leaves both conventions possible.

[Simulated trials](cell_kick.json) · [Guide](cell_kick.py) · [Independent predictions](test_cell_kick.py) · [Volume consequence](../row_26/timelike_band.md)

## 2a · Calibrate the applied step without a moving wave

Use the [five cells](../row_30/README.md#the-comparison) from 1207 to 1237 on Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the two lower preparations f=−1,0 separate. Add m=1,2,−1 to each odd link oriented down the guide. Repeat on even links instead. Close each circulation outside the guide, with the same exterior for all ten addresses. One uninterrupted sweep takes two continuing records. Within-cell contacts A precede between-cell contacts B. Both counts keep the electric writes and prices live. The auxiliary fields, exterior, preparations and coherent detectors are supplied.

Put the lower at index 4, holder 1239. At count one let p be the probability at index 5 and u the odd projection on indices 4,5 including the matching writes. At count two measure r at 6 and the odd projection w on 5,6. Use separate copies and unconditional frequencies. The sharp neutral transfer gives g=π/4 on the short branch. With Dₑ,Dₒ the rightward price increments, the active pair generator after a common shift is diag(0,D)+g(I−swap). Its mean is conserved through the visit. The second pair starts with weight p on its left alone. Hence

    Dₑ = g(1−2u)/p,       Dₒ = g(p−2w)/r,       Δ = Dₑ+Dₒ.

This gives Δ=m/18 radians per cell per count. For a lower, moving across one link changes its electric reading by three. Adding m to the existing reading changes that price difference by 6mχ. Thus Δ/(6m) measures χ=1/108 in both placements and at both magnitudes. The order of local prices matters. Even though a full turn is invisible to an isolated phase, shifting either D by 2π would reduce its transfer below .063 by the bound g²/(g²+D²/4) at the shifted setting. The measured p and r/p exceed .49.

## A held transfer and current test

Use the [positive frequency ray](../row_26/timelike_probe.py) of the original untilted guide at signed k. Prepare equal weight across five cells, with cell ratio −exp(ik). At counts 0,1,2 compare the two central neighbouring cells 1239–1238 and 1244–1247. For their vectors a,b record the two unconditional ports ‖a−b‖²/2 and ‖a+i b‖²/2. Multiplying each by five and subtracting one gives cosine and sine of the envelope pitch.

Translation by one cell adds Δ times the identity to either active pair generator. A translated output therefore acquires exp(−iΔ) per count relative to the translated input. All dependencies of the two tested cells fit inside the guide. For **both branches** the new pitch at count n is k−nΔ modulo a turn. Two preparations test different uses of this transfer,

* Δ → 0 → −Δ changes the sign of the pitch.
* 3Δ → 2Δ → Δ stays on one side.

The intermediate zero is a spatial reading during the drive. It need not be a stationary preparation.

**Predict the branch weight too.** On fresh trials after the sweep, remove the added circulation and project the central cell on the original guide's positive ray at k′=k−2Δ. The probability per original attempt is W/5. To predict it let A,B be the two pair rotations from the sharp calibration. For incoming unit ray h let u=A h and z=−exp(i(k−Δ)). Up to a common phase the outgoing central vector multiplied by √5 is

    y = (B₂₁ u₂/z + B₂₂ u₁, exp(−iΔ)(B₁₁ u₂ + B₁₂ z u₁)).

Indeed B couples the right entry of each cell to the next left entry. The two such rotations contributing at the centre differ in their common price by Δ. Square the overlap of y with the target ray to predict W. The tests reconstruct the input and output rays from the untilted rotations, using the measured unshifted link increment and its negative.

**Check motion.** On fresh copies pass that ray coherently at every cell without leaving a location mark. Restore the base fields and release for two more counts. Use five times the gain at 1239 from the first to the second additional count, retaining every rejected trial as zero. The central output depends only on the three undisturbed interior cells of the first sweep. Hence the predicted current is W times the independently calibrated target current. No trajectory or velocity at intermediate zero is inferred.

| f | m on odd links | Incoming current | Current during drive | W/5 at −Δ | Transmitted current |
|---|---:|---:|---:|---:|---:|
| −1 | 1 | .596379 | .596379 | .057691 | −.172027 |
| −1 | 2 | .673273 | .672297 | .018603 | −.062624 |
| 0 | 1 | .328034 | .327811 | .156980 | −.257475 |
| 0 | 2 | .511077 | .511382 | .095383 | −.243741 |

All 24 flights agree with the predictions within 10⁻¹² numerically. Reversing the drive and pitch reverses the direction of the selected return. In the same-side trials the transmitted current keeps the input sign. Moving the added field to even links preserves all pitch transfers but changes the branch probability by more than .00006 in every trial. During the drive the current still has the incoming sign on all launches. The outgoing analyser distinguishes a channel with reversed motion.

At absolute error ε=10⁻⁸ per raw probability including rounding, p>.497 and r>.247 give errors below 4ε and 11ε on Dₑ and Dₒ by the displayed ratios, including 1.01ε on g. The positive cosine branch gives at most 6ε per pitch by the sine port. Current errors are at most 10ε. With rays and preparation fixed, the two phase factors in the predictor cost at most 30ε in norm and the two rotations at most 10ε by integrating their centred generator errors. Thus the prediction error on W/5 is below 17ε including readout. These are conditional resolution requirements.

## What selects an origin?

Suppose the entire **real** impulse in these units is the integrated price gradient, with no reciprocal turn transferred to the support. Suppose physical momentum is odd under direction reversal. The same-branch transfer then requires

    P(3Δ)−P(Δ) = P(Δ)−P(−Δ) = 2Δ.

This fixes P(Δ)=Δ and P(3Δ)=3Δ on the tested grid. Even without fixing the unit, the two equal impulses exclude a nonzero signed offset in P(k)=a k+c sign(k). The carrier c=π would require an additional signed 2π on the reversal alone. A common unsigned offset cancels in every difference and needs a separate symmetry test.

The real price gradient is calibrated independently. Its complete identification with mechanical impulse remains a hypothesis. A discrete translation sees only exp(iP), and a reciprocal turn can be exchanged with a periodic support without changing this phase. The data therefore do not by themselves fix the absolute canonical momentum used for a curved ray. A real recoil balance on the support would test the missing assumption. The electric coefficient is constant in this comparison. Neither an intrinsic running coupling nor the onset from the lightest charged excitation follows.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.cell_kick"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_cell_kick"
~~~
