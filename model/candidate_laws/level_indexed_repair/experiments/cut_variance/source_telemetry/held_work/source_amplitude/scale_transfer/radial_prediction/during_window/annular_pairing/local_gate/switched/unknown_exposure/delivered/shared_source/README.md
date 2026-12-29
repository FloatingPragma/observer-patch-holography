# Which paid task measures the entropy change in a receiver's record?

Observer 43 can receive two different sequences of payments even when both contain 526 entries and let it spend exactly 549 units in the later task. On bounded Level 202 opening 1500, **one additional payment from observer 1 to observer 4 distinguishes those sequences**. At uniform exposure to the sixteen placements, the rarer sequence has probability 4/16 and the other 12/16. This fixes the modular-score difference of 43's two outcomes at **ln(3) nats per additional payment**. The coefficient comes from the counted outcome multiplicities. The aperture, powered reporting tree, uniform exposure and choice of recorded question are supplied. [Received reports and funding marks](../README.md) · [Bilateral ticket reader](read.py)

## The reading at each end

Observer 43 keeps the ordered incoming slots and payloads between its two funding marks. Call that record R. Observer 4 starts at its local reporting mark and counts the uninterrupted initial payments from 1. Its next different entry closes the count. The reader matches every one of these payments to its issue on 1's door to 4. On baseline placement 0 the first ticket has ordinal 643 and the last 825. Observer 4 records them at credits 1901 through 2083. On placement 2 the last is ordinal 824 at credit 2082. Observer 43 receives 526 payments and later pays 549 in both cases.

| Opening 1500 at uniform placement exposure | Placements per R outcome | Consecutive payments 1 → 4 | Later units spent by 43 |
|---|---|---|---|
| Baseline source timing | 12 common, 4 rare | 182 common, 183 rare | 549 on every placement |
| Annular source timing | 12 common, 4 rare | 182 common, 183 rare | 550 on every placement |
| Core source timing | Four outcomes of size 3 and four of size 1 | Same 182/183 test misclassifies rarity on 6 of 16 placements | Varies |

The baseline and annular rare placements are 0, 1, 4 and 5. The annular series tests the frozen classification on the same opening with a different source. The comparison was selected from existing paid books. The core series gives a direct failure of transfer. A second control changes what 43 keeps. Including the two absolute frame credits splits the baseline reports into classes of sizes 4, 4 and 8. In the annular series it gives four equally likely outcomes. The full dated annular register has a constant reference modular score, although the counts at 4 still differ. [All classes and clock endpoints](readings.json)

## The finite energy and entropy identity

Let W be the count at 4 less the common 182 payments. The reference probability of each R is exactly (3/4)·3^(−W). Its modular score K = −ln p(R) therefore equals ln(4/3) + W ln 3. On this two-outcome algebra the score is an independently read, normalized local task count.

For any redistribution of the placement probabilities, write x for the new probability of the rarer reference outcome, and define D(x‖¼) as the relative entropy between the corresponding two outcome distributions. Since the new mean of W equals x, the change of measured record entropy is

**H(R) − H₀(R) = (x − ¼) ln 3 − D(x‖¼).**

At the reference, dH(R) = ln(3) d⟨W⟩ for **every** variation of the placement weights. For 0 < x < 1 the magnitude of the finite correction is at most (16/3)(x − ¼)². Increasing x to ½ gives an entropy rise of (¾) ln 3 − ln 2 ≈ 0.130812 nats while the entire distribution of 43's redemption count stays fixed on each source arm. [Finite balance and quadratic bound](WorkScore.lean)

**Gravity test.** If R supplies the varying shared regional entropy on this preparation, if the physical-volume variation vanishes, and if entropy is stationary with the same region's proper boundary area A, the independently surveyed area must satisfy η dA/dx = −ln 3 at x = ¼. This gives an area target without fitting work to the area measurement. Identifying the physical regional algebra matters because the dated annular control gives a different target. The proper ball, its fixed volume, the area measurement and stationarity remain open. A paid task here measures a dimensionless modular score. A stress in physical units, including any independently inventoried ordinary-matter contribution, and a prediction for motion and lensing still require the rest of the [shared-record gravity theorem](../../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean).

## A second local contact isolates correlations

On placement 5 of opening 1504 the four tested timings are baseline, core only, annulus only and both. Observer 13's uninterrupted first receipts from 4 at its local funding mark number **40, 39, 41, 40**. Observer 43 distinguishes all four alternatives by the frame length (526, 526, 530, 530) together with its receipts from 64 (53, 54, 54, 55). On each pair with annular timing fixed, the complete dated redemption assay, 43's original probe entry, both frame endpoints and even the total reporting payments agree.

Expose the two matched timings equally with total probability 1−x, and the two unmatched timings equally with total probability x. Both individual switch probabilities stay at ½. The complete distributions of aperture current, 43's redemption, and total reporting payments stay fixed. Every additive function of the separate switch settings therefore also has constant mean. The absolute difference of the count at 13 from its baseline of 40 has mean x. At the **chosen** reference x = ¼, the modular score of 43's four-outcome record equals ln(8/3) + ln(3) times that absolute difference. The same finite balance holds for arbitrary perturbations, with relative entropy now taken on four outcomes. Along the stated marginal-preserving family the correction reduces to D(x‖¼). On placement 5 of opening 1500 all four counts at 13 are 40 while all four received words at 43 differ. This second calibration depends on the preparation and on the reference exposure.

Run `python3 -ISB read.py` for the analysis of 128 native reporting frames. Reacquire the source books with the [paid report experiment](../acquire.py). Check `WorkScore.lean` in the repository Lean toolchain.
