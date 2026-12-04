# OW-19 draft · Test extra gravity without assuming a dark particle

OPH’s alternate target is the positive additional pull that shared records predict for clocks, galaxy motions and light. The calibrated clock-pair material completes the source-to-gravity proof. In 115 held-out SPARC galaxies the deep profile gives 0.151 dex error, about the same as the empirical radial-acceleration relation. The frozen transfer overshoots six selected diffuse dwarfs and underpredicts six of seven KiDS-bright lensing bins. The new Level 202 rim experiment measures a six-bond resting-energy contrast. Its conversion into non-luminous active stress on the observers’ physical region is unverified. [Proof, source measurements and fit replays](../GRAVITY_CHAIN.md#what-orbits-and-light-measure)

**HOLD · Criterion-change proposal and research draft.** The current OpenWave row fairly tests whether a model produces a stable, neutral massive excitation. That is a particle test. If the intended target is explaining the extra gravity inferred by observers, requiring that excitation assumes a mechanism that those observations do not measure. Reciprocal Seam does not need a separate dark particle for its proposed explanation. We seek no credit under the current wording and propose no change to the existing mark or pin. [Published criterion](https://github.com/openwave-labs/openwave/blob/3b8e70c20af310738568c9a94ff2d75aff651dab/MODELS.md#L121) · [Official cell](https://github.com/openwave-labs/openwave/blob/3b8e70c20af310738568c9a94ff2d75aff651dab/MODELS.md#L454) · [Common audit](../../gravity_submissions/README.md)

On the original cut, the collective signed sum has eight exterior completions at zero and four at either extreme. Retaining both signs separately changes that count to four per pair. This identifies exactly how a choice of compared records changes the entropy split. The independent mechanical stress of the same overlap still needs to be identified. [Matched causal interval and boundary premise](../../row_26/causal_stationarity/SHARED_BIRTH_DIAMOND.md)

## Proposed observable-first criterion

**With ordinary matter and its gravitational calibration fixed, derive the signed excess gravitational response from the model's own independently identified source. Account for at least one held-out gravitational reading without fitting a new coupling or a source profile to that reading.**

For a particle explanation, production and free persistence can identify the proposed source. For a non-particle explanation, measure the source through shared regional records. For both, compare the same source against ordinary matter and tie it to independent clock, orbit or lensing records. A successful isolated neutral-excitation test may remain separately named as such. It is neither a requirement for the non-particle route nor by itself evidence that the extra attraction was explained.

## OPH's alternative and its measurement chain

1. **Read what the observers share.** Two observers can still see the same fair marginal signs while their comparisons detect a changed joint law. On the matched radius-3,000 Level 202 preparation, the recorded collar outcomes have a nonzero modular score contrast. Keep the reference and which records are admitted fixed before the change. This identifies a source input. It does not identify energy with Shannon entropy or assume that any positive entropy change carries positive mass. [Matched source](../TWO_COLLAR_SOURCE.md)
2. **Calibrate the resting source independently.** Compare the work, traction and energy or momentum flux of ordinary material and the held joint contrast using the same measured proper region. Match the ordinary contribution, vacuum and coupling, with supports and boundary terms accounted for. The regional modular contraction must have the measured action-stress normalization and appropriate small-region scaling. So far the connected electrical work is zero and the held material return detects a pause but no overlap-dependent proper area. Those detector nulls locate a missing attachment, rather than excluding every possible physical overlap stress. [Electrical field work](../../row_26/field_budget/README.md) · [Held return](../../row_26/held_ruler/README.md) · [Compression and flux controls](../GRAVITY_CHAIN.md)
3. **Use the same metric response.** Establish the measured Einstein premises on that source. Subtract ordinary-matched Einstein comparisons at the same coupling. The finite result bounds `|Δ(G+Λg) − 8πG_N ΔT_overlap|` by the sum of the residuals. In the static weak spherical exterior, a positive measured enclosed active-stress contrast `ΔM_act = ∫(Δρ + Σ Δp_i) dV` yields the extra inward acceleration `G_N ΔM_act/r²`, with the finite errors propagated. This is the non-particle mechanism. It predicts what clocks, orbits and light will record on the attached optical branch. No direct detection of a microscopic gravitational pull is needed if the measured antecedents already force it. [Full derivation](../GRAVITY_CHAIN.md#the-finite-implication-from-a-local-weighing-to-gravity) · [Machine-checked difference and sign](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean#L149)

A [late-receiver replay](../LATE_COLLAR_READOUT.md) makes the missing input explicit. Observer 0 can confirm both tagged birth comparisons at the held cut. For the native mechanism, independently establish the signed ordinary-normalized collar coefficient on that decoded proper region or prove it from an equivalent precursor. No directly detectable local gravitational pull is required once the theorem premises are attached.

The [native guard replay](../NATIVE_GUARD_CORRELATION.md) supplies a nonzero joint comparison on the current electric law without imposing an input correlation. Keeping both native births gives the late receiver a measurable selection effect. The source sign or electric covariance is not a normalization of the active stress.

## What would clear the scientific hold under the proposed test

Freeze the ordinary calibration and measure the same two-birth source's normalized resting stress and fixed-volume boundary response. The candidate must predict a positive enclosed active source above the propagated uncertainty for the claimed extra attraction. A wrong sign, a signal that tends to zero at the required scaling, or a mismatch with the held ordinary normalization can defeat the proposed source identification. For an astronomical application, independently fix where and how much overlap stress occurs, then withhold a clock, orbit or lensing comparison. Recovering galactic and early-universe observations additionally requires the distribution and clustering of that source. Identifying the finite mechanism on Level 202 does not establish that distribution. [Profile and held checks](../../../../../../cosmology/oph_dark_matter_paper.tex) · [Abundance programme](../../../../../../code/cosmology/record_abundance/README.md)

The chamber study is archived as a separate neutral-excitation comparison and is not the next gate on the OPH route. The proposed criterion has not been adopted. The alternative remains a research draft pending its own measured antecedents. [Separate chamber study](../FILTERED_NEUTRAL.md) · [Atlas explanation](https://floatingpragma.ai/experiments/reciprocal-seam-row-19.html)

Bounded component replay from RER:

```sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
base=model/candidate_laws/reciprocal_seam/openwave
node "$base/row_19/two_collar_source.mjs" --manifest "$archive/level202-r3000/manifest.json" --verify
node "$base/row_26/field_budget/replay.mjs" --archive "$archive" --verify
python -B "$base/gravity_submissions/check_evidence.py" 19
```
