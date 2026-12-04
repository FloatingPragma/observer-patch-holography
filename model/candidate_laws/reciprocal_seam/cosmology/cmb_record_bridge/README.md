# From a joint observer record to one CMB bandpower

**Result.** A Level 4 observer's first-load records and the same addresses' sharp electric comparisons give an exact mixed load–charge measurement. The signed seam records reconstruct the same number as the local stock readings. A second, conditional theorem says exactly what it would take for a collection of such records to predict one calibrated CMB bandpower. The archive does not yet supply that physical calibration.

## What the small sphere actually measures

In the complete Level 4 sphere, receiver 0 records which origins it can name and each origin's first sharp load `n`. At the same origins, the matched shot-0 electric cohort supplies sharp charge `q₀` at preparation, `q₁` after primary repair, and signed flux change at both ends of each completed seam. These are two linked detector records. The electric read is not something receiver 0 itself acquired in the arrival journal. The release is `20261203-electric-seams-v1` and the run manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Both producer source hashes and all six input file hashes were checked. [Release semantics](../../RUNS.md#reading-a-charge-transfer) · [Exact receipt](receipt.json)

| Origins receiver 0 can name | Origins | Change in net charge, in `e/3` | Change weighted by first load minus one, in `e/3` |
| --- | ---: | ---: | ---: |
| Through journal version 47 | 2,342 | −3 | +363 |
| Through last productive version 95 | 5,113 | 0 | +696 |

For a chosen set of origins, assign each recorded address its weight `wᵢ = nᵢ − 1` and all other addresses weight zero. Orient each completed seam once. The opposite outward signs reported at its two ends imply the exact finite identity

```text
Σᵢ wᵢ (q₁ᵢ − q₀ᵢ) = Σ_{seams i→j} (wᵢ − wⱼ) Fᵢⱼ.
```

The checker computes the left side from the address-joined sharp stock records and the right side from the 6,789 completed undirected seams. It checks reciprocal geometry, matching service codes, both signs, and every local balance. An abstained seam is excluded rather than counted as a measured zero. The constant-weight control cancels at receiver 0's seal. The mixed projection does not. Centering both readings across its 5,113 recorded origins gives the exact empirical covariance `696/5113` in `e/3`. A third check explains it entirely by the counted repairs: each complete nonzero transfer contributes `+6` in these units and each partly seen one `+3`. At version 47 the count is 59 complete and three partial. At the seal all 116 nonzero transfers are complete. This is a covariance over named addresses in one prepared run, not an ensemble covariance, a stress tensor, a sky map, or a clock calibration. The journal version chooses which addresses enter the calculation. It does not date the sharp charge changes.

## What the finite theorem establishes

Suppose named observers have calibrated a finite source model and can agree on the same set of covariance measurements. For independent source bins, write `p ≥ 0` for their powers, `y = A p` for the exact readouts, and `b · p` for one physically calibrated detector statistic. Each TT, TE or EE angular band has its own `b`. For example, if the real gains on one independent bin are `t` and `e`, that bin contributes `t²`, `t e` and `e²` to the three respective response rows. With a band of modes and a known measurement window, sum the corresponding gains with the declared weights.

For the class of all strictly positive bin powers with no fixed normalization, **the target is uniquely determined if and only if `b = Aᵀc` for a vector of coefficients `c`.** The prediction is then `c · y`. If a readout-invisible direction `v` changes the target, the explicitly positive spectra `1 + max(v,0)` and `1 + max(−v,0)` give the same measured rows and different target values. The row-span theorem also has a deterministic error rule. For measurements `ỹ` with coordinate errors bounded by `ε`, residual `r = b − Aᵀc` with `max |rᵢ| ≤ δ`, and certified total bin power `Σpᵢ ≤ M`, the error is at most `Σ |cⱼ| εⱼ + δM`. A tiny residual is not enough if the allowed total power is uncontrolled or the coefficients magnify detector noise. [Lean proof and axiom audit](../../../../../Lean/Screen/FiniteCmbBandpower.lean)

When the source admits correlations between bins or species, use rows acting on the *full* symmetric source covariance instead of assuming powers are independent. The same row-span test works on the declared allowed linear covariance space provided its positive cone contains a relatively open set. To see necessity, take an invisible symmetric matrix `H` which changes the target. Add a small multiple of `H` to an allowed positive-definite covariance to get a second allowed positive-definite covariance with identical readouts. If admissible sources obey further exact constraints, the ambiguity must be tested within that narrower class. In particular, use any known normalization as one of the measured rows. To apply the diagonal error budget, justify that diagonal model, or bound omitted cross-covariances separately.

The exact three-bin controls keep the calibrated gain fixed within each example. They use strictly positive sources and positive-definite detector covariance matrices. The same two measured rows can imply `TT = 5` and `TE = 5` while permitting `EE = 9` or `7`. In the second control they imply `TT = EE = 5` while permitting `TE = 3` or `−1`. Thus a match to both auto-powers is not, on its own, a polarization cross-check. These are synthetic controls on the inference, not alternatives claimed to be physically realized by the archived seed. [Exact countermodels](receipt.json)

## What to close next

1. **Measure the source on the same preparation.** Commit two perturbations that differ in the journal-addressed load and sharp paired charge records. Include a no-perturbation comparison and a charge-balanced, spatially rearranged comparison. Use named nearby observers and independent calibrated stress or metric-clock readings to rule out proposed source couplings that give the same native records. The exact seam identity above proves conserved charge change on this instrument. It gives neither energy per first-load unit nor the observed stress response to redistributing charge. A physical source premise must supply those readings, the density/volume conversion and the associated momentum and stress, with their covariance rather than just separate means. [Source and geometry requirements](../../../../../cosmology/physical_cmb_theorem_program.md#required-constructions)
2. **Calibrate one transferred detector band before asking for the whole sky.** Use a background with the same observer time, volume and source normalization. Send known pulse preparations through the proposed radiation/matter history. Have near and far observers compare temperature and two analyzer orientations through release, with dark, reversed-frame and parity controls. A theorem can substitute for a direct detector measurement when its premises are measured on this same construction and establish the actual hot radiation transport and scattering. The existing hierarchy applies once those inputs are supplied. [Boltzmann transport derivation](../../../../../cosmology/oph_boltzmann_transport_derivation.tex) · [Native source and transfer program](../../../../../cosmology/oph_cosmology_finite_source_cmb_program.tex)
3. **Audit the certified target row.** Freeze the mask, units, angular window and transfer calibration. Try a row-span certificate for that one band using same-source readouts. A successful certificate predicts that comparison without solving the entire radial inverse problem. If there is a hidden direction, record two preparations or model extensions giving the same available readouts and different predictions. Then add the smallest radial measurement that actually separates them. The Level 202 sector means remain charted initial-load averages until these steps connect them to a detector. [Radial data contract](../../../../../code/cosmology/SIMULATOR_RADIAL_CONTRACT_330.md) · [Archived Level 202 sectors](../defects.md#six-directions-in-the-origin-address-chart)

The bridge makes a prospective held-out test possible. Nothing in the current receipt licenses comparing the size of the load–charge covariance to the CMB amplitude, or assigning new physical TT, TE or EE values to OPH.

A [follow-up on the complete Level 2 sphere](../native_source_calibration/README.md) finds independent regional load and charge contrasts on one named repair and separates the individual seam flux with one exact face step. It gives the precise work-meter requirements and proves why a closed pair comparison cannot calibrate either additive source coefficient.

## Reproduce

From `reverse-engineering-reality`:

```sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B model/candidate_laws/reciprocal_seam/cosmology/cmb_record_bridge/reproduce.py "$archive" --verify
cd Lean
lake env lean Screen/FiniteCmbBandpower.lean
```
