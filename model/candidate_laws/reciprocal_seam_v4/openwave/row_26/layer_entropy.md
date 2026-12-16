# Can one report follow a moving profile?

**None of the 4,140 deterministic reports has both required entropy slopes.** Of the 58 that cancel two independent hidden changes, 23 respond only at release, 23 only two writes later and 12 at neither appointment.

[Checker](layer_entropy.py) · [Exact changes and counts](layer_entropy.json) · [Independent branch replay](test_layer_entropy.py) · [Aperture prediction](layer_aperture.md)

## 2a · Same three signs on fresh copies

Use [entry 1235 and its moving preparation](layer_current.md), with holder 3 as centre. Start at the uniform three-upper blank and vary along D there, or let B then A act unobserved first. At the selected appointment holders 2 and 3 perform [the joint comparison](live_overlap.md). Record 23 before B, then 12 and 34 after B. Leave 45 unmeasured. Apply the same deterministic function to these three bits in both experiments. Keep every attempt. The signs are ordered 000 through 111 with odd coded 1.

| Direction | Eight frequencies or derivatives |
|---|---|
| Blank × 40 | 13, 6, 6, 3, 7, 2, 2, 1 |
| D at 0 × 32 | 16, −16, 0, 0, 0, 0, 0, 0 |
| D at 2 × 32 | 7, 1, −7, −1, 1, −1, −1, 1 |
| V₀ at either × 32 | −240, 240, 240, −240, −80, 80, 80, −80 |
| U at either | all zero |

The [stationary controls](regional_null.md) preserve the site profile. The Shannon slope of a partition is the negative sum of each bin's frequency derivative times the log of its blank count out of 40. The common log 40 cancels. The checker compares prime exponents of those integer counts for exact zeros. Among the 58 reports cancelling both controls, exchanging the final two bits gives an exact pairing. The original slope at 2 equals half the exchanged slope at 0. Only the binary event {000,010} versus the rest gives a positive initial slope in this class, ln(21/19)/2. Its later slope vanishes. Reflecting the apparatus reverses both moving derivatives while preserving the controls.

## 2b · Conditional test of the two rulers

For a fully enclosing kernel proportional to t minus squared range, the signed site changes sum to zero at both cuts. At 0 holder 3 gains one unit from 4, giving response 1. At 2 holder 5 gains one from 2, giving 1 minus the squared 35 range. Thus one fixed nonzero gain predicts the later-to-initial slope ratio −2 for the field ruler or 1−3a for the colour ruler with **theoretical** a = 2(1+1/√5)/3.

Even dropping the hidden controls, 128-bit interval logarithms give these strict lower bounds on absolute ratio mismatch.

| Initial slope | Reports | Field | Colour |
|---|---:|---:|---:|
| Nonzero | 3138 | .01569 | .00437 |
| Positive | 409 | .02076 | .00437 |

The .00437 bound is smaller than the .0121 square error allowance of the [sampled colour trial](../row_27/spoke_trial.md). A measured exclusion by this margin requires a tighter combined uncertainty on the ratio and ruler. The exact hidden-control test needs only two nonzero predictions. This checks the first derivative of a fixed three-sign report. It leaves open other regional measurements, randomized reporting and the physical length and area calibration.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.layer_entropy` from RER.
