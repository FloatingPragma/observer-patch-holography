# Chime

**Chime gives a conditional 2+1D field result. The full OPH chain remains open.** Four fully enrolled spheres reached their load minimum. Independent observers recovered identical field reports. A local comparison circuit started with independent meters and gave the required free scalar covariance in a controlled refinement limit. The clock and ruler of the spacetime paper give a de Sitter description of the spin preparations. The records do not yet identify those preparations with locations in the reconstructed field.

[Law](SPEC.md) · [Field proof](FIELD.md) · [Holographic decoding](DECODING.md) · [Scorecard](SCORECARD.md) · [Numerical results and hashes](results.json) · [Records](records/) · [Comparison plan](PLAN.md)

## How it works

Two neighbours record their loads and split the total evenly, with a fair bit for an odd unit. Their last transfer nudges shared corner meters. Each meter compares its position with its neighbours and its rate with zero. A comparison writes a noisy answer and turns the phase in proportion to the squared discrepancy. Both actions belong to the proposed law.

A receiver predicts the motion caused by the preceding reports and subtracts it. Even receivers that learned the answers at different times agree on the residuals. The calculation starts from independent local Gaussians. It derives a bound on the remaining difference from the vacuum in all nonconstant modes. The phase law, its timing and canonical meters are supplied. The load-only records cannot establish this result. The difference-and-rate comparisons are an additional dynamical assumption with the same free limit as the paper's field step.

## 1 · Full settlement

| Homes | Fair passes | Strict repairs | Defect pairs remaining | Pairs remaining if odd units stay put | Distinct preparation meter reports |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 5 | 3 | 0 | 1 | 288 |
| 80 | 121 | 12 | 0 | 8 | 5,640 |
| 320 | 56 | 47 | 0 | 29 | 107,712 |
| 1,280 | 402 | 184 | 0 | 124 | 2,007,936 |

[Every pair of local histories](SPHERE.md) agrees under two legal orders. “Remaining pairs” counts the lesser of the numbers of doubles and vacancies anywhere on the sphere. Stopping is almost sure with ideal fresh coins. Each stored run stopped. With other microphysics or changed local priorities the records need not agree.

## 2a · From the shared histories to a field

On each sphere observer 0 and the last numbered observer obtained the same signed preparation and detector tapes by [neighbour exchange](delivery.py). On the largest sphere the last report reached them at their own versions 47 and 43. They used the same preparation, eight local comparison counts between probes and a common record of the impulse signs. They can do the analysis after receipt. The delivery check models no finite bandwidth limit.

| Homes | Calculated maximum relative covariance error bound | Late residual RMS in predicted standard deviations | RMS ignoring preparation history | Measured kick response / predicted | First series of fresh trials |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 34.58% | 0.994 | 1.693 | 0.9994 ± 0.0075 | 4,096 |
| 80 | 16.71% | 0.838 | 2.657 | 0.9907 ± 0.0073 | 1,024 |
| 320 | 8.52% | 1.002 | 3.863 | 1.0010 ± 0.0192 | 192 |
| 1,280 | 4.23% | 1.037 | 5.713 | 0.9995 ± 0.0260 | 32 |

The bound is calculated for the ideal instrument from the finite theorem, independent of sampled outcomes. The two RMS columns use held terminal readings of one primary history per size. Ignoring history means using zero predicted displacement at the same conditional width. The last response column uses fresh monitored trials under the same settled load transcript. Errors are one standard error across trials. These comparisons neither count independent universes nor exclude a classical simulator of the Gaussian signals.

**What could have failed.** On the largest primary run, holding the release phase at zero in the prediction gives a late residual RMS of 10.83. A separate replay with the physical release phase muted gives 0.98 under that prediction and 7.92 under the active one. The first few modes are a harder test. The table gives their early-late symmetric cross moment. The finite prediction includes the small remaining preparation error.

| Homes | Ideal quiet prediction | Exact finite prediction | First trials | Fresh check |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 0.2350 | 0.2082 | 0.2120 ± 0.0055 | |
| 80 | 0.3916 | 0.3856 | 0.3413 ± 0.0198 | 0.3810 ± 0.0142 |
| 320 | 0.7474 | 0.7462 | 0.5207 ± 0.0821 | 0.7742 ± 0.0579 |
| 1,280 | 1.4782 | 1.4781 | 1.5494 ± 0.4350 | |

The first 80- and 320-home experiments missed the finite prediction by more than two standard errors. The fresh checks used 2,048 and 512 trials respectively. The two pooled readings were 0.3678 ± 0.0116 and 0.7050 ± 0.0479. All individual estimates remain in [results.json](results.json).

The [proof](FIELD.md) takes the ideal comparison law to a free massless field after centring and removal of the common coordinate. It uses the OPH refinement theorem and the iterated flat-patch limit. The experiment checks one release interval per size. The proof supplies the extension to other intervals under the same rule. The proof is mathematical prose with numerical cross-checks. It has no Chime-specific Lean verification.

## 2b · What the same history says about a static patch

A [sharper terminal reading](DECODING.md) on the 80-home preparation resolved both the square and fourth-power correlations of two overlapping spatial averages. This tests a prerequisite for reconstructing depth. It leaves the momentum spectra of both channels and their history filter unmeasured.

A [spin comparison](CLOCK.md) driven by the final signed seam reports produced paired-clock rates within 0.0030–0.0043 RMS of the static-patch formula. Two of 40 optical likelihood differences exceeded three estimated standard errors. Interpreting the chosen ruler and clock as physical remains an assumption. On the 320-home sphere an independent [tagged route](SKY.md) took 42 central ticks where direct static light would take 22. The gate signal fails. A light signal reconstructed from the field could be different.

The most useful remaining test is a clock and a return signal formed by the same persistent excitation in the reconstructed field. Predict a third receiver's time using the first two, with the ruler fixed before the comparison. The [finite meter tests](RESET.md) also leave a local finite implementation of the scalar memory open.

## Reproduce

From the repository root with the project's Python environment active, run

```sh
python -m model.candidate_laws.chime --level 1 --observer 7
python -m model.candidate_laws.chime.replay
python -m pytest -q model/candidate_laws/chime
```

The first command generates one new complete simulation in memory. The second checks the receipt hashes and recomputes the comparisons from saved reports. The tests also repeat every primary preparation, check an independent follow-up, detect altered journals and compare the muted control. This is a standalone candidate. The default model remains unchanged.

[Acquisition commands, trial design and record encodings](REPLAY.md)
