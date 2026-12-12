# Do two local colour hands time the charged delivery?

**Adding one light quantum changes the difference of the two hand angles by 0.12510 radians. The relative phase of the two delivery times stays at 1/84 radian.** The additional light is visible to each hand. The charge never couples to that particular light mode on this apparatus.

[Measured contacts and light comparison](../README.md) · [Colour hand](../../../row_27/phase_source/stationary/radiation/optical_mass/gateway/NOTE.md) · [Readings](clock.json) · [Native loop check](loops.mjs) · [Calculation](compare.py) · [Independent checks](test_compare.py)

## One wait, separate copies

Use footprint 79044661257994 from release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies the contacts, loads and charges. The three-face boundary, initial static field at A, radiation, coherent controls and terminal measurements are supplied on fresh copies. These are calculated probabilities. No new clock readings were acquired in the archive.

A at 1553752664 can deliver its negative single to B at 1553752667 before or after one free field comparison. Read a hand at A on copies with the charge still at A and at B on copies where the charge moved early. Stop immediately before the second pulse. The B arm includes the field disturbance of that early move. The two hands are terminal detectors. On further copies run both coherent pulses without either hand measurement.

| Added light | Angle at A | Angle at B | B minus A | Delivery phase |
|---|---:|---:|---:|---:|
| None | 0.188920 | 0.184381 | −0.004540 | 0.011905 |
| One quantum on half the trials | 0.107287 | 0.164633 | 0.057347 | 0.011905 |
| One quantum on every trial | 0.024196 | 0.144756 | 0.120560 | 0.011905 |

Each angle is the argument of the measured complex coherence. The middle row mixes probabilities before taking the argument. Both arms have one counted comparison under [c3 and c6](../../../../SPEC.md#declared-construction).

## How to check the contrast

**Charge.** In the three face orientations of the [source receipt](../light.json), the A to B transfer has face sums (0,3,−3). Its radiative part lies entirely on the normalized direction (0,1,−1)/√2. The additional light occupies the perpendicular direction (2,−1,−1)/√6. Both have eigenvalue 7, so the free step keeps them separate. The exchange acts as identity on the second oscillator. Its rotation is common to the early and late alternatives and cancels from their interference for every input to that oscillator.

Keep arrivals with the first oscillator empty, summing all outcomes on the second. With the early path marked the joint probability is k = 0.485184039. With the two paths coherent, read k(1 + cos δ) = 0.970333698 and, with a quarter turn at B, k(1 + sin δ) = 0.490959903. The late phase relative to the early one is δ = 1/84, entirely explained by the static cost 1/28 at exposure 1/3. As a sensitivity control one extra [antipodal pair of turns](../../coherent_reference/README.md) at B changes δ to 1/84 + π/6. Copying the path removes both contrasts.

**Hands.** Subtract 1553752000 from all offsets. Stage the two orders of one colour and one lower on 664–667 at A or 667–666 at B, using the separate words in the receipt. The original colour direction is prepared on the replica. A ten-exchange circuit restores all stocks. Its directed write is four thirds on every link in the circulating order and zero in the parked order. The loops run opposite to faces 0 and 1. The replay checks both orders for all three colour labels with the field parked. Apply the commissioned splitter, loop, signed colour exposure and balanced exchange, inverse loop and inverse splitter of the linked hand experiment. Include both output orders. The read may disturb the copy.

For either face let Rλ = 4² λ/(2κΩλ), with κ = 18 and Ωλ = √(λ − λ²/36). The vacuum variance of the loop angle is T = (R₄ + 2R₇)/3. The second oscillator contributes r = 2R₇/3 at A and R₇/6 at B. Its one-quantum characteristic function differs from the vacuum by the factor 1 − r. If the occupied fraction is p and the oriented mean magnetic reading is u, the two quadrature probabilities are (1 + Re m)/2 and (1 + Im m)/2, where

    m = cos(1/3) + i sin(1/3) exp(−T/2) cos(4u/κ) (1 − p r).

The early write gives u = 1 at B. The late arm gives u = 0 at A. The replay also integrates both exits of the Collider hand directly. Independent number-basis checks use the three magnetic translations.

**Continuous control.** Supply a coherent displacement of the second oscillator with magnetic means (2t,−t,−t) and zero added electric means at readout, using the inverse step for preparation. This gives u = −2t at A and 1+t at B, with p = 0. At t = −1 and +1 the added energies agree, yet the hand differences are 0.017980 and zero radians. The difference varies continuously while the charge phase stays fixed, so an integer number of hidden phase turns cannot restore a common nonzero slope.

The comparison tests a specific identification of hand angle with elapsed proper time. A common nonzero conversion from this hand difference to a rest phase after subtracting the electric cost fails here. The hand responds to local magnetic fluctuations. The experiment does not establish a difference in proper duration or a zero mass for the charge.

From the research checkout with the archive mounted and the matching Collider checkout adjacent, run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.clock.compare ../large-defect-collider --verify
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/light_balance/clock
```
