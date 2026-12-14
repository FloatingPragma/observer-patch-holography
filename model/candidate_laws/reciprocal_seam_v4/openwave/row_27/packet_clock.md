# Would a longer flight explain the changed signal?

**All six transmissions change shape in a way that cannot be reproduced by a gain and a random extra number of ticks.** On two of the three paths even a signed filter common to both directions fails. The same receiver separates two small programmed waits chosen at the scale of the competing radius predictions. It cannot convert the actual change into either radius by this calibration.

[Trial](packet_clock.py) · [Readings](packet_clock.json) · [Checks](test_packet_clock.py) · [Two proposed areas](../row_26/overlapping_balls.md)

## 2a · Follow one transmission for six records

Keep all five holders 291–290–481–483–480 exchanging on the [Level 4 release](../row_26/shared_relays.md), seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive supplies the bridges and priority order. These are simulated follow-ups with the balanced exterior, active colours and [two supplied preparations](../row_26/overlap_reference.md) of the shared experiment.

Use the [contact-timed tag](../row_26/live_prompt.md) on each triple. Insert a random one of twelve rays or the uniform blank at the sender immediately before its inward contact. Use launch boundary zero for A and one for B. At each receiver count elapsed from that appointment on the supplied alignment. Ask for the same ray on fresh terminal copies, with no intermediate measurement. Include every outcome. Write X for the reference and Y for the full uniform comparison. The entries are match probabilities minus blank match probabilities, divided by 2/3. Each blank gives 1/3. No signal appears at zero or one.

| Direction | Arm | 2 | 3 | 4 | 5 | 6 |
|---|---|---:|---:|---:|---:|---:|
| 291 → 481 or 480 → 481 | X | .208954 | .140236 | .586403 | .216303 | .233329 |
| | Y | .240385 | .129808 | .564904 | .193059 | .209623 |
| 290 ↔ 483 | X | .208954 | .140236 | .416702 | .063055 | .004470 |
| | Y | .240385 | .129808 | .383113 | .065435 | .038856 |
| 481 → 291 or 481 → 480 | X | .208954 | .208954 | .575198 | .575198 | .231249 |
| | Y | .240385 | .240385 | .564904 | .564904 | .209623 |

The receipt indexes holders from zero in path order. Common colour rotations preserve each initial preparation and commute with every visit. Rotating the tag and detector together leaves the probability unchanged. The replay uses one basis ray. Independent checks sum all twelve on the first triple, in both directions. The receivers on the ends wait after the second and fourth visits, whereas the middle receiver has another exchange. Those live contacts matter even after the first arrival.

### A timing change that fails

Allow a different gain and any distribution of nonnegative integer extra delays on **each** direction. Then for a delayed copy of X,

    Yₙ = Σⱼ hⱼ Xₙ₋ⱼ,    hⱼ ≥ 0.

No normalization of h is needed. The first coefficient is Y₂/X₂. On 291 → 481 even that contribution alone predicts more than .161 at count three. The observed value is below .130. Further delayed copies cannot remove the excess.

For each next reading subtract every earlier coefficient times its shifted signal. The residual must equal the next coefficient times the positive X₂. Bound earlier coefficients recursively by interval division, intersecting each with the nonnegative half-line. The receipt reports the first failed count and the **minimum excess in contrast units** scaled by 10¹⁰. All six fail by four and all six with X and Y interchanged fail by six. The smallest excess is above .030 even allowing .000301 per contrast, which covers .0001 per raw probability and rounding. These are required resolutions.

### A reciprocity test allowing signed responses

Suppose a scalar response per preparation is shared under direction reversal. Permit arbitrary fixed causal filters for the two directions, including different hardware responses. Assume ordinary discrete convolution on the compared tick units. A transmitted sequence is the convolution of the direction filter with the preparation response. Multiplication commutes, so with arrows denoting opposite directions,

    Y→ ∗ X← = X→ ∗ Y←.

For the outer triples the difference at index five is ±.006587 with error below .000488. For example, the first product there is Y→₂ X←₃ + Y→₃ X←₂. Even independent gains on all four records cannot restore agreement. Divide each sequence by its first contrast. The change in the count-three to count-two ratio then differs between directions by more than .12 after errors. The middle triple passes this test.

This rules out the stated scalar factorization. The launch phases are different in opposite directions. A two-phase apparatus, a change of local coupling with preparation, sampling of a continuous waveform at different phases, multiple channels or a time-dependent source can evade the comparison. No fundamental violation of reciprocity follows.

## 2b · How small a change could the clock resolve?

The [fixed-volume spatial construction](../row_26/volume_control.md) gives area ratio .838394 and proper radial length ratio 1.057943. For comparison, take the reciprocal area .869247 and solve the **same spatial volume equation separately at full strength**. This gives dimensionless sectional curvature .617154 and length ratio asin(√(.617154 × .869247))/√.617154 ≈ 1.046205. The latter fit drops the common linear curvature law. Neither construction supplies an optical lapse.

Use the nominal length increments only to choose a sensitivity test, with a unit reference interval. On reference copies alone hide a delay of two additional undisturbed visits before launching with probability p = .02310 or .02897. Count from the original appointment in both settings. This changes the **mean programmed wait** by .01174 count between settings. Because each extra sweep restores the undisturbed preparation, the control reads

    Zₙ(p) = (1−p) Xₙ + p Xₙ₋₂.

Withhold p. At the receiver compare Z₆/Z₄ to the prediction at p = .026. The sign of Z₆ Z₄(.026) − Z₄ Z₆(.026) distinguishes the two waits on every path. It is insensitive to positive scalar gain. At the tested amplitudes the margin exceeds .00024 with the same .000301 error per contrast. The score is affine in each of its five inputs separately, so the 32 corners suffice. The independent replay also launches two visits late while all contacts remain active.

The control distinguishes **ensembles of integer waits**. It gives no fractional arrival time on a single shot. Converting such a comparison into a radius would require separately calibrated clocks, a physical path and speed, the lapse along the path and a stable mapping from transit to the received waveform. The observed colour change fails even the unrestricted extra-delay test above. Proper area, gravitational delay and bending remain unmeasured.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.packet_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_packet_clock"
~~~
