# Can the observers predict a pattern that keeps its amplitude?

**2a · No opening pulse.** Home 0 can predict later oscillations in **38 of 41** eligible angular bands. An ordinary noisy Gaussian model of the same instrument predicts 37.04 passes on average. At a proposed latitude of 30°, **none of 34** combinations passed the joint test of input forecasts and persistence. In all 23 combinations with successful input forecasts, the amplitude in **each** later window exceeded 1.82 times its initial value. Growth alone rules out agreement within 25% in these cases.

[Screen forecasts](coherence.py) · [Forecast scores](coherence.json) · [Angular continuation](continuity.py) · [Window comparisons](continuity.json) · [Tests](test_coherence.py) · [Interactive comparison](https://universes.floatingpragma.ai/#stability)

## Preparation and clock

The [20 local settlements](https://floatingpragma.ai/experiments/lss202-data.html#arc-unforced) cover four seeds per level from 0 to 4. Each [run](quiet.py) has the same load journal as its [pulse counterpart](campaign.py), with every external launch entry zero. Load transfers, the thermal opening, detector noise and recoil remain. The paired preparations share random inputs. The analysis uses the no-pulse records alone.

Home 0 and the last home verify the same active digest through [delivery](../receive.py). Count each origin's active writes from 1 through settlement. Delivery and seal versions add no field samples. This is a retrospective prediction after delivery. Its windows depend on the final record length. It does not establish when one home could issue the prediction during repair.

## Predicting the two detectors

The [round chart](../geometry.py) and [pinned operator](../bands.py) supply the basis and frequencies. For each normalized eigenvector v of BᵀB with eigenvalue k, project the reported rate onto v and the closing seam and pin readings onto Bv/√k. In groups of 2ℓ+1 directions for ℓ = 0,…,4, set θ = 2 asin(h√k/2), with h = 1/3. The first floor(N/2) writes determine a and b separately for each direction by least squares with rate and closing weights 2 and 1.

    rate(j)  = a cos((j−½)θ) − b sin((j−½)θ)
    close(j) = a sin(jθ) + b cos(jθ)

Freeze both coefficients. Split the remaining writes into two consecutive windows, giving any extra write to the first. Require at least one cycle between the first and last reading of the shorter window for the slowest direction. Level 0 has only 12 corners and at most six writes. It contributes no band test.

In **each** window and detector, the summed squared error over the band must beat zero, the training mean, reversal at the split, and a training refit at 1.25θ. All forecasts freeze at the split and use no later readings or transfer impulses. The comparison model separately conditions on the recorded transfers and simulates 199 noisy histories per band with the prescribed thermal and measurement variances.

| Level | Forecast passes / eligible | Mean passes in simulations | Products with passing inputs / tested |
|---|---:|---:|---:|
| 1 | 2 / 3 | 2.81 | Outside latitude test |
| 2 | 10 / 10 | 9.40 | Outside latitude test |
| 3 | 11 / 11 | 10.10 | 6 / 6 |
| 4 | 15 / 17 | 14.72 | 17 / 28 |

Adding a coherent wave of coefficient 8 to copies of the reports gave 40/41 passes. Inverting that addition halfway through gave 0/41. These controls test the reader. The actual records need no extra coherent signal to explain their pass count.

## What survives at 30°?

For each of the eight Level 3 and 4 histories, fit the training half and each later window separately with the same phase origin. Form the complex displacement (b + ia)/(2√k). Express the finite modes in area-weighted spherical harmonics by least squares. Multiply two or four angular patterns, keeping eligible tuples of degree n = Σℓᵢ + order/2 − 1 through n = 4. Project the products by quadrature and apply the [regular latitude profiles](../LATITUDE.md). This yields 27 pairs and seven quartets. They reuse inputs. They describe conditional coherent patterns, distinct from the [fluctuation strengths](FLUCTUATION.md).

**Zero contribution.** At (n, ℓ) = (2, 0) the radial numerator 4 sin²(30°) − 1 vanishes exactly. The code sets that component to zero to avoid floating-point leakage. It contributes nothing to the comparison. The tuple and its other components remain, including ℓ = 2 for the (1, 1) pair.

Let C₀ be the training coefficient vector and Cⱼ the later vector. For amplitude ratio g = ‖Cⱼ‖/‖C₀‖ and alignment c = Re⟨Cⱼ,C₀⟩/(‖Cⱼ‖‖C₀‖), the squared relative error is

    ‖Cⱼ − C₀‖²/‖C₀‖² = 1 + g² − 2gc.

Require passing input forecasts and relative error ≤0.25 twice. Even a threshold of 1 gave zero passes. The closest direction and phase match among combinations with passing inputs was Orison (2, 2) in [L4-1805](https://floatingpragma.ai/experiments/lss202-data.html#arc-unforced-L4-1805).

| Active writes | Amplitude ratio | Alignment | Relative error |
|---|---:|---:|---:|
| 1–319 | 1 | 1 | Training |
| 320–479 | 3.341 | 0.846 | 2.551 |
| 480–638 | 4.656 | 0.932 | 3.742 |

Repeat the entire selection on each Gaussian simulation, maximizing the smaller of the two alignments among tuples with passing inputs. **140 of 199** searches matched or exceeded 0.846. A single-tuple comparison would miss this selection. The simulations produced four joint persistence passes in total across the 199 searches. Neither the shared products nor the two later windows count as independent discoveries.

**Control limitation.** On copies with an added polar wave, 33/34 combinations passed at amplitude 80 and 34/34 at 800. Inverting the 800 addition halfway through gave 0/34 joint passes. A common sign flip cancels in even products. In a separate replay the product tolerance alone still accepted all 34 inverted copies. The signed input forecasts rejected them. These exploratory tests leave other patterns, motion, occupation and lifetime open. They identify no separate particle species.

## Replay from raw files

Verify the [no-pulse manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-arc/20261218-spectra-v1/unforced/manifest.json) against SHA-256 `b993374aed660ec108de2ee7f9c03019fa8fc00ec03f03fe010230543b11d621`. Check each run manifest against its entry and put it beside `home.json`, `pass.npz` and `versions.npz` under `UNFORCED/L3-1804/` and the other 19 run names. From the repository root these commands regenerate both JSON reports in the source directory.

~~~sh
p=model.candidate_laws.unison.round_screen.spectra
python3 -B -m "$p.coherence" UNFORCED CACHE
python3 -B -m "$p.continuity" CACHE
python3 -B -m pytest -q model/candidate_laws/unison/round_screen/spectra/test_coherence.py
~~~

The first command checks file hashes and receipts before projection. The second checks active digests against the forecast report. To reproduce the product-only control, inside `continuity.assess` tally `max_errors[:4] <= .25` before applying `passed`. The counts in order are 0, 33, 34 and 34. The [tests](test_coherence.py) cover phase reversal, simulated noise moments, quadrature, the latitude zero, amplitude drift and the recorded joint decision rule.
