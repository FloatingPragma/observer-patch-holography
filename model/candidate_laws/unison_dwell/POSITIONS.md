# What the position reports add to Counter

**2a · A separate reading of propagation.** In all eight settled [Counter histories](COUNTER.md), the position reports favour coherent coupling between neighbouring corners over keeping only the diagonal of the same kick. Even after giving both predictors every measured rate, the position reports favour local exposures over a spatial mean or a dipole. They add little evidence about the curvature correction.

[Decoder](positions.py) · [Every score and receipt](positions.json) · [Independent checks](test_positions.py) · [Instrument](../unison/candidate.py)

## Preparation and reading

Home 0 and the last home, 79 or 319, verify the same active digest in each of four L1 and four L2 settlements. There were no launches. Use the 290 active writes summed across trials, excluding relay and seal events. For each trial of length T, retain the last T−floor(T/2) writes for the position comparison. This gives **146 writes and 157,704 scalar position values**. Count each shared reading once. This is a retrospective analysis of the same archive. Some edge reports have already appeared in displacement tests.

At each retained write use the opening average of the two readings on every edge, the closing edge reading, and both opening and closing pins at every corner. The load comparison uses the opening **difference**. Its imprecision is independent of the average under the equal Gaussian error law. The active stop depends on the load path. Counters update from past mid-write rates. The position columns enter neither decision. No hand sign, simulator coordinate or random seed supplies a reading. The instruments share a field, so position and rate are correlated.

## Conditional prediction

Fix the verified load path L, including transfers. Use the [round calibration](../unison/round_screen/geometry.py), h = s = 1/3, thermal opening variance 1.5, gradient G and pin m as in [the rate model](read.py). Write B = [G above mI]. Each position report vector measures Bx with independent error variance 1/s per component. Each half kick gives recoil covariance sBᵀB/4. The rate measures momentum after the first kick and recorded impulse, with error variance 1/(2s). The drift adds covariance sI/2. Recoil stays in the prediction even for marginalized readings. A thin QR factorization B = QR reduces each position update to QᵀY with gain R. Include the Gaussian density of the orthogonal pure error in the reported logs.

Let E and H denote early and late rates, and Y the late positions. Integrate out all early positions. For each rule compute

    log p(Y | E,H,L) = log p(Y,H | E,L) − log p(H | E,L).

Both terms use sequential Gaussian prediction with counter decisions determined by the rates already read at each write. The joint pass processes each retained opening, rate and closing in that order. The rates-only pass marginalizes every position. The difference of the two **whole-window** scores is a conditional log density. It uses even the last rate to evaluate earlier positions. It cannot serve as an online position forecast. No truncation to an observed feedback-bit class is used. The conditioning is legitimate because the rules only use earlier rates for feedback, and the load contrasts are independent of the position means and meter errors under this instrument. Approval of a hand sign is never a selection condition.

## All comparisons

Changes affect only the coherent rule. The diagonal rival keeps every diagonal entry of K(d), including curvature, with the same drift D, force, correlated recoil and detector geometry. It removes the off-diagonal coherent kick. The omitted rival removes only the curvature correction. The common rival replaces d in both K and D by its area-weighted mean at that write. The dipole rival does the same with the [area-weighted constant and dipole projection](lift.py). These are forecasts from the same rate history.

| Counter minus rival, nats | Late rates | Joint | Conditional positions | Positive trials out of 8 | Conditional without longest |
|---|---:|---:|---:|---:|---:|
| Diagonal kick | 7,841.78 | 19,337.89 | 11,496.11 | 8 | 1,809.14 |
| Common exposure | 121.31 | 157.51 | 36.19 | 6 | 15.32 |
| Constant and dipole | 116.47 | 153.56 | 37.09 | 7 | 17.14 |
| Omitted curvature | 10.210 | 10.375 | 0.165 | 5 | −0.059 |

The last two columns refer to conditional positions. L2-41503 alone contributes 9,686.97 nats against diagonal and 19.96 against dipole over its 69 retained writes. The totals are realized scores under the specified continuous-error calibration. The columns overlap. They cannot be added as independent evidence. The common and dipole controls change both drift and kick, so the comparison cannot locate the exposure effect in one of those operations alone.

**2b · Scope.** The receivers agree on the measured columns. These comparisons test a discrete response in a supplied optical chart. They give no independent proper-time standard, free trajectory, area or speed measurement. [The restriction on a round conformally flat lift](LIFT.md) concerns a particular geometry. A projected rival losing here cannot rule out a different lapse model or identify a physical spacetime. A classical Gaussian instrument has the same score. The reference law remains Unison Arc. The final law remains open.

## Reproduction

From the repository root run

    python3 -B -m model.candidate_laws.unison_dwell.positions
    python3 -B -m pytest -q model/candidate_laws/unison_dwell/test_positions.py

Where the existing rate decoder applies, every per-write rate score agrees with both the decoder and the archive to within 1.2 × 10⁻¹³ nats in this run. The diagonal control has no archived rate decoder. A separate three-corner calculation forms affine columns for every opening, closing, impulse, recoil and drift noise on a nonconstant feedback path. A single dense covariance factorization checks each rule with all, late or zero positions, including the diagonal case. A change to the unused early position reports leaves the scores invariant.
