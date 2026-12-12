# Independent numerical audit · 12 December 2026

**The two-wait identification works on this calibrated finite construction.** The charge-response scale and later pair comparisons follow conditionally. The tests leave the quantum reference, phase convention, common clock rule and physical identification of the apparatus as inputs. No OpenWave grade moves on this evidence alone.

I read the [plan](DESIGN.md), [follow-up](FOLLOWUP.md), [inference](infer.py), [acquisition](measure.py), [smaller experiment](followup.py) and [original terminal construction](../../row_23/released_onset/acquire.py). I replayed the scripts and checked all four tests and [Scale.lean](Scale.lean) with warnings treated as errors for Lean. I then did a separate calculation from the two JSON banks and the Level 1 archive without importing their routines. Calculations use release `20261203-electric-seams-v1`, seed 2026120113.

| Input | SHA-256 |
| --- | --- |
| [Catalogue](../../../runs/manifest.json) | `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a` |
| [Complete sphere](../../../runs/level1-seed2026120113.npz) | `7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e` |
| [Visibilities](visibility.json) | `416007920da51879ac6bf2f2ab29214228bfa721e009d8124a60bc4ff9c57fe7` |
| [Held records](../../row_23/released_onset/records.json) | `82b5a7fa61678a1aeb1699ff5e298abc8513364dae501f0fdc5f0262a960dfb7` |

## Independent inversion and propagation

I reconstructed the 105 oriented seams, incidence D and the 27 faces by connectivity of directed ports and merging across inactive edges. For two contacts the sign is negative exactly when their two incidence columns have positive inner product. All 5,460 stored signs agree. The polarizations correspond to parked versus simultaneous transfers on disjoint contacts and a difference of the two allowed destinations at a common owner.

Let X and Y be the two log-loss matrices. The neighboring singular values around rank 26 are .0154228316 and 1.21 × 10⁻¹¹. I used pivoted QR of X² to get an orthonormal basis Q for the resolved support. With S = QᵀXQ, bisection for 60 steps on [0,1] solved

    tr(4 S (I + S²/θ²)⁻¹) = tr(Y).

This uses no fitted mode frequencies. The result was θ = .0833333333335082. The maximum second-matrix residual was 1.87 × 10⁻¹². The complement of QQᵀ agreed with the gradient projector D⁺D to 2.20 × 10⁻¹¹. The supplied chart independently gave the same update operator to 1.31 × 10⁻¹¹ for h = 1/3.

I checked propagation without evaluating any mode angles. Put A = 4 S² (θ²I + S²)⁻¹ and lift the following recurrences with Q. Include identity on the complement for E and zero there for L.

    E₀ = I,  E₁ = I − A,  Eₙ₊₁ = (2I − A) Eₙ − Eₙ₋₁
    L₀ = 0,  L₁ = S,      Lₙ₊₁ = (2I − A) Lₙ − Lₙ₋₁ + 2S
    Fₙ = θ Σₘ<ₙ Eₘ .

The original terminal data have a diagonal of three at count zero after division by their storage denominator. The predicted unit transfer has diagonal one. Dividing the archived electric impulses by three gave maximum absolute error 7.39 × 10⁻¹⁰ over all 9,225 pulse entries. Omitting that division gives error 2 at release. In original electric units the conditional phase increment per pulse is 2θ/3 = 1/18, exactly the normalization used in [the earlier response](../../row_23/released_onset/PROOF.md).

For each of 12 arms I formed the complex visibility from the three blank fractions. The independent recurrence for L and F predicts them at 1,025 waits with maximum absolute error 3.35 × 10⁻⁹. Bisection of the six signed sums on [.045,.095] gave .079409631, .084478644, .063690783, .065376567, .062808592 and .062244729 in the [published order](assessment.json). This verifies a crossing in each bracket. It makes no assertion of a unique zero outside that check.

## Smaller acquisition and the phase check

Using the 26 recorded pivot columns J, I formed X[:,J] X[J,J]⁻¹ X[J,:]. The pivot block's condition number is about 323. The largest difference from the full matrix is 1.69 × 10⁻¹¹. For a single second-wait read on seam j, replace the trace by the quadratic with vector Qᵀeⱼ and use Yⱼⱼ on the right.

| Second wait with the reduced first bank | Settings in all | θ | Largest unit-pulse error | Largest complex error |
| --- | ---: | ---: | ---: | ---: |
| Largest first diagonal 37–78 | 2,485 | .0833333333240 | 1.123 × 10⁻⁷ | 2.442 × 10⁻⁸ |
| Alternative 0–3 | 2,485 | .0833333334500 | 2.523 × 10⁻⁷ | 1.320 × 10⁻⁷ |
| Trace using all 105 singles | 2,589 | .0833333334077 | 2.036 × 10⁻⁷ | 9.222 × 10⁻⁸ |

Errors in the table are rounded upward. The 37–78 choice also gives the six full-bank crossings at the quoted nine places. Both 0–3 and the reduced trace give .084478645 for 25→1 and .062244730 for 10→25. Those two last-digit shifts illustrate why the agreement is specific to the acquisition and precision. The reduced calculation reuses a subset of an already completed survey. It does not establish a minimum among other methods.

The phase from the 1–3 receiver with the 10–11 bit toggled after two comparisons is .003831417625 radians. The conditional difference cancels a common local offset. It is 2θ times the off-diagonal unit pulse at the first comparison, .02298850575. A common positive covariance multiplier leaves this phase alone. Using this single phase and the reduced trace calculation returned a multiplier of 1.249999999 for the planted 25% increase. The largest complex residual after correction was 1.74 × 10⁻⁷.

The absence of wrapping is checkable here. The norm of Eₙ is at most 1/cos(π/6). A conditional word has coefficient vector of norm at most 3. Even the inflated one-step phase increment is bounded by 3 × .104167 / cos(π/6), well below π. This test does not distinguish arbitrary mode-dependent noise or an extra interaction phase depending on both words.

## Reach of the result

These are rounded model probabilities, with no finite-shot evidence at this precision. The scale bracket in [the analysis](README.md) propagates visibility rounding on the stated branch. The other errors above are numerical comparisons, with no interval certification for all late waits. The separate code path checks inference and normalization, while sharing the original simulation inputs. Earlier receiver results were known. Only the full first-wait matrix and the second-wait trace enter the primary inversion. The phase correction separately uses one later ratio and cannot claim that ratio as a new prediction.

The result identifies hq²/(2κ) under common transfers, the positive-frequency oscillator law and the chosen vacuum. Recovering h or κ separately uses the additional area, incidence and charge standards. A chart voltage, an action calibration and a waited response on these observers' records do not by themselves fix physical distance, a time in seconds or a running coupling.
