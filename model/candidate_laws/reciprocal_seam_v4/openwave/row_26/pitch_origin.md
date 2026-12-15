# Does a kick identify the momentum centre?

**The counterpropagating phases reveal their common shift on the guide. They still admit both momentum conventions.** Two angular settings at one ring would distinguish them over part of the proposed survey without assuming its lapse or curvature. The test needs independent bearings there.

[Simulated records and conditional controls](pitch_origin.json) · [Reconstruction](pitch_origin.py) · [Checks](test_pitch_origin.py)

## 2a · Shift both phases on the same guide

Use the two [turning pitches](turn_pitch.md) for each electric preparation separately. Keep the five Level 4 cells from 1207 to 1237, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. For either magnitude k prepare the two rays with pitches σk, σ=±1 and **the same direction of current**. Apply the [odd-link circulation](../row_23/cell_kick.md) of one unit, closed outside the guide. This is a simulated follow-up with supplied drive, phase comparisons and matching electric writes.

On a sharp lower at 1239, the two local transfers and odd signs give the price gradient Δ=1/18 per cell per count by the linked calibration. Independently compare the cells (1239,1238) and (1244,1247) on fresh trials after n=1 and 2 continuing counts. The two unconditional fringe probabilities multiplied by five, less one, give cosine and sine of

    xσ = σk − nΔ.

The half difference returns k while the mean returns −nΔ on all four settings. The sine inversion uses positive cosine. Since |xσ|<.19, 10⁻⁹ absolute error per port costs under 5.1 × 10⁻⁹ on each inferred angle. This sensitivity assumes the specified launch.

**Why the lift is invisible.** At every integer cell j,

    exp(i(π + σk − nΔ)j) = exp(i(σ(π+k) − nΔ)j).

Calling the first a known alternating carrier times an envelope, or the second a bare spatial phase, gives identical vectors including the internal rays and electric alternatives. Equality at launch persists under every identical guide operation, including coherent sums, reflections, controlled shifts by whole cells, or later choices conditioned on earlier reports. Reversal through zero would distinguish the lifts if the entire **real** momentum transfer to the support were independently known. The phase kick measures no such recoil. The [shifted velocity test](timelike_offsets.md) addresses a particular massive curve.

## 2b · A prospective two-setting test without fitting a metric

At a single radius use both pitches k₁<k₂ from **one** field setting. Let Pᵢ=kᵢ+κ in cell units, with the same offset on both settings and opposite signed momenta for each pair. Compare κ=0 to π or larger whole-turn lifts. Require the [isotropic angular response](turn_pitch.md#2b--what-the-opposite-phases-buy) with unchanged local splitting and common additive potential U. Write Lᵢ± for the two slopes of the bearing to the outward radial direction per swept azimuth, each measured in the same positive direction of motion. Put

    Yᵢ = −(Lᵢ+ + Lᵢ−)/2 = √F + B aᵢ,      aᵢ = ωᵢ/(vᵢ Pᵢ),
    B = −r√F N′/N.

If Y₁>Y₂>0, the intercept √F is positive precisely when Y₁/Y₂ < a₁/a₂ for a₁/a₂>1. For κ≥π the right side decreases with κ. On both guide calibrations,

    a₁/a₂ = [α₁ k₁/(α₂ k₂)] (κ+k₂)/(κ+k₁) < 1.92,

including [the frequency, pitch and current errors](turn_pitch.md), with αᵢ the measured envelope ratios 15 and 3. The same inequality holds for signed lifts κ≤−π. Thus a measured ratio above 1.92 excludes those alternatives even with freely chosen positive F and lapse gradient. It need not exclude smaller offsets. Different windings per setting or a different ray law are outside this test.

**Conditional examples.** For a de Sitter blank and κ=0 the predicted ratios at radii 1/4, 3/8 and 1/2 are 5/3, 95/41 and 3. The latter two still exceed 1.92 with ±.1 error in each mean slope around these predictions. At 1/4 the carrier gives exactly the same two means with another positive √F and another B. These are artificial controls. No bearings were measured on the line.

**If a common force is visible**, the difference of the same two rays gives an independent test even at the inner ring. Write bᵢ=vᵢ(Lᵢ+−Lᵢ−)/2. Then bᵢ=C/Pᵢ with C=r√F U′/N. Hence

    κ = (k₂ b₂ − k₁ b₁)/(b₁−b₂).

An envelope gives b₁/b₂ above 2.6, while κ≥π gives below 1.016. Use this only with b₂ and the difference resolved away from zero. For U′=0 both vanish. The applied longitudinal kick has not been identified with a transverse force. Position-dependent dispersion or a branch-dependent force would require another comparison.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.pitch_origin"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pitch_origin"
~~~
