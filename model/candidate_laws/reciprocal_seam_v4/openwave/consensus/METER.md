# How far does the measured entropy balance take us?

**Observers 0 and 16 can infer the same entropy slope and the same contact energy change.** The exchange of probability between records is enough to check stationarity of a finite information bound. To use it for gravity they must also be able to identify the associated proper area and stress on the same fixed-volume family. An independently proved correspondence would suffice even at curvature below the detector resolution.

[Operation](meter.py) · [Predicted comparisons](meter.json) · [Analytic and interval checks](test_meter.py) · [Scalar transfer in Lean](Balance.lean)

## First use the same material for both comparisons

Prepare the two-colour marker on 0–16–12 in the [four-word test](CUT.md#a-family-with-identical-position-records). At the first switch, the two end amplitudes are x = z = cos t/√2, and the middle one is y = exp(iδ) sin t. The inverse first visit and the phase δ specified there are supplied. Use a fresh trial for each phase setting and stop. With the two opposite choices t = ±asin(1/3) all location readings agree at counts zero, one and two. Yet the calibrated mean generator differences at launch are .698132 for background 1 and .698120 for vacancies.

The adjacent odd probabilities coincide at p = |x−y|²/2. Both observers can infer the second probability from their [own position readings](CUT.md#two-local-reconstructions). The electric contribution is constant. The contact price has slope 2g p′ with g from the [independent bridge settings](../local_energy/BRANCH.md). With the ends balanced the first switch has zero mean price change. At the reference t = 0, the **next** change is −.196350 or −.188543 in the two backgrounds. A first-switch control with only the last endpoint occupied at the switch gives −g. [A different preparation](STEADY.md) extends equality of means to every switch.

Record odd versus even on 0–16 together with the tip label at 12. The four possible joint answers have equal probabilities at zero. There is one exterior completion for odd and three for even. At p = 1/4, v = p′ = −cos δ/√2. In nats the interior entropy slope is v ln 3 and the mean log completion slope is −v ln 3. The ratio of entropy slope to phase slope is ln(3)/(2g) = .6993983. Reading the tip as the interior instead gives zero entropy slope on the same joint record. The [sharp colour preparation](ENTROPY.md) establishes a separate stationary reference without selecting an inverse preparation.

## Which hypotheses are now covered?

The [record bound](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1016) follows by counting the possible completions. A two-sided maximum on a fixed-volume family gives zero first variation of **interior entropy plus the capacity term**. Neither the entropy of the interior alone nor the number of screen dimensions establishes that maximum. The [saturation theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40) needs the physical dictionary on the same family.

For a binary record with completion ratio m and probability derivative v, the following table gives the one-direction calculation. Write s for the entropy derivative, a for the area derivative, d for the phase derivative and e for its electric part. All quantities must refer to the same events, variation and unit timelike direction.

| Premise | Status for these releases |
|---|---|
| Reference even/odd probability ratio m, with s = v ln m | Verified for the four-word comparison (3) and repeated three-word comparison (2) on the specified registers. |
| d = 2g v + e | Verified using electric readings and odd signs. The observed e changes with the preparation. |
| Same proper volume and independently defined area difference ΔA between even and odd, a = −v ΔA and η ΔA ≈ ln m | Open. Defining area by the completion count would set the desired conversion by convention. |
| Independently calibrated T ≈ k d and ln m ≈ 2π C k (2g) | Open. The contact clock fixes phases. It supplies no regional stress calibration k. |
| Geometric response a ≈ −C(G−Λ) on that region | Open. C = 4πℓ⁴/15 for the small-ball comparison. G and T here denote contracted tensors. |

If the area conversion has error ec, the phase gain error eg, stress error eT and geometry error ea, [record_to_direction](Balance.lean) proves

    |G − Λ − (2π/η) T| ≤
      (|v| eg + |2π C k e| + 2π C eT + η ea + |v| ec) / (η C).

This checks the scalar transfer with η and C positive. It charges the electric remainder once. It does not set the conversion factors using the target. For exact bulk and geometry relations and stationary generalized entropy the residual vanishes. To obtain the full equation apply the [finite directional theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175) with spanning directions and controlled reconstruction. The [paper](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1160) distinguishes ten directions for general tensors from five under its static assumptions. The result would then predict how the specified observers compare ranges, directions or elapsed records once the relevant geometry and probe hypotheses hold. The present contact calculation alone reaches no curvature or coupling value.

Use the [common replay](README.md#replay). The Level 1 manifest is the one given in [CUT](CUT.md).
