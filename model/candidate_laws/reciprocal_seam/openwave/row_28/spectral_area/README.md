# Can short electric echoes predict the lowest tones?

[Three constrained variations on the full measured charts](rigidity/README.md) predict all six low frequency bins and the five reversed Level 4 triangles.

**On registered Level 4 the measured product is 1.019, against 1 on a round sphere. The flat control gives 1.801.** The product uses an area estimate from many short signals and frequencies from two long ones. The three low tones split. Taking only the lowest gives 0.992. The clock step sets the units. The conversion into a physical vacuum curvature remains open.

[Design and detector revision](DESIGN.md) · [Readings and digests](record.json) · [Replay](read.py) · [Algebra](Spectrum.lean) · [Controls](test_spectrum.py) · [Directions](SKY.md) · [Level 202 version](../light_area/PAIRED.md)

## What is measured

On the complete registered charts of Levels 3 and 4, each rim group takes a turn launching a unit circulation on its rim. Use separate copies. The observers compare signed electric readings with the parked preparation from the initial comparison through 130 further comparisons. They add the differences in the launch orientation. This uses a balanced circulation, the same stock restored and the launch contrast scaled to one. The [return experiment](../operational_endpoint/README.md) supplies the protocol. It requires a full rim, including its signs. Observer 0 and the readers of its first two incident rims also compare two longer records, each of 65,536 readings. All records are simulated follow-ups on archived enrolments, under the [declared chart, free step and comparison calendar](../../../SPEC.md#declared-construction). The records are aligned by local comparison counts after the launch. Interpreting a count as the same proper duration at every station is an extra premise.

The [previous comparison](../mechanism_record/README.md) set the radius by the lowest three frequencies. Here the short signals predict the low frequency scale without looking up the low lines. They are sensitive to the same field, so we test the overlap explicitly. The comparison is retrospective. The small spheres are calibration tests. Level 202 stays fixed.

## Why two readings per launch calibrate every coefficient

Let C contain the signed rim columns. Put G = CᵀC, D = diag(d), where the simulator uses dᵢ = h²/(2aᵢ) for chart weight aᵢ. Starting from U₀ = I with V₀ = 0, the electric differences are C Uₜ, and the recorded vector yₜ consists of the diagonal of G Uₜ. Eliminating the magnetic update gives

    Vₜ₊₁ = Vₜ − 2D G Uₜ,     Uₜ₊₁ = Uₜ + Vₜ₊₁.
    (G ∘ G) d = (y₀ − y₁)/2.

Here ∘ squares each entry separately. The second equation determines d without supplying h or the chart weights to the reader. On a connected dual graph with at least three faces, G is its Laplacian, with repeated sides counted and bridges cancelled. In a row, the squared degree dominates the sum of the squared edge multiplicities. The inequality is strict where two different neighbours occur. A nonzero kernel vector would have to propagate its maximum absolute entry along every edge until reaching a strict row. This is impossible. Two faces sharing all sides give a singular control.

## From short records to the forecast

The real symmetric matrix Z = √D G √D has eigenvalues z = 1 − cos φ. For one line write pₜ = cos((t+1/2)φ)/cos(φ/2). It obeys the measured second-order recurrence with p₋₁ = p₀ = 1. Conjugating the update by √D and taking the trace gives

    vₜ = d · yₜ = Σ z pₜ.
    bₘ(p) = 2⁻ᵐ Σⱼ binom(m,j) pₘ₋₂ⱼ = (1−z)ᵐ.

Reflect negative indices by p₋ⱼ₋₁ = pⱼ. One binomial step averages adjacent indices. The [Lean shift and window identities](Spectrum.lean) therefore recover Σ z³(1−z)ᵐ by applying bₘ − 2bₘ₊₁ + bₘ₊₂ to v. This is exact finite algebra. The following interpretation is a test.

For one two-dimensional wave channel, count modes in a circular shell of wave numbers k in inverse light ticks. Its flat density is A·2πk dk/(2π)². With z ≈ k²/2 this becomes A dz/(2π). Define

    aₘ = 8π binom(m+4,4) Σ z³(1−z)ᵐ,       xₘ = 4/(m+5),
    A = (xₘ a₂ₘ − x₂ₘ aₘ)/(xₘ − x₂ₘ).

Integrating the filter on [0,1] gives 1/[4 binom(m+4,4)]. A trial density (A + Bz)/(2π) gives aₘ = A + Bxₘ, so the combination cancels the linear term. There is no exact linear-density assumption on the graph. The result is signed. Increasing the width indefinitely on a fixed finite sphere gives zero. A physical interpretation requires a controlled intermediate range. The [Level 202 comparison](../light_area/PAIRED.md) demonstrates why the local filter outputs cannot simply be counted as positive areas.

On a round sphere of radius R the first angular modes have squared frequency 2/R² and A = 4πR². Predict a frequency scale √(8π/A). Stop the scan halfway to √3 times this scale. Compare the product I = A mean(z)/(4π) with 1. The difference step uses 2z as squared frequency. The continuous phase convention uses φ² instead.

## Results and controls

| Complete comparison | Widths 16,32 | 32,64 | 64,128 | Last pair with low modes removed from area |
|---|---:|---:|---:|---:|
| Level 3 registered | 0.811 | 0.989 | 0.998 | 0.902 |
| Level 3 fully enrolled | 0.769 | 0.962 | 0.988 | 0.970 |
| Flat torus 25 × 25 | 1.392 | 1.741 | 1.787 | 1.512 |
| Level 4 registered | 0.836 | 1.019 | 1.019 | 1.017 |
| Level 4 fully enrolled | 0.770 | 0.964 | 0.991 | 0.991 |
| Flat torus 50 × 50 | 1.400 | 1.751 | 1.801 | 1.796 |
| Level 3 registered, step 1/4 | 1.219 | 0.822 | 0.988 | 0.975 |

The last column uses mode assignment by numerical diagonalization, with the first three modes removed from the area sum, six for the torus. The torus has six equal first eigenvalues. Its single peak cannot measure multiplicity. At step 1/3 the regular triangular torus of side n has first z = 2(1−cos(2π/n))/9. With the regular optical area 3√3 n² the product tends to π/√3. The control has a positive gap of its own.

The first 32,768-sample detector at relative amplitude 10⁻⁸ returned bins 264, 276, 281, 285 and 288 on registered Level 4. The revised detector at 10⁻⁶ on twice the length gives 562, 570 and 577. Every revised low peak is within a bin of an independently calculated mode and conversely. The recorded first-scan extras are absent from that spectrum. These tests address a known signal in ideal arithmetic. A one-bin shift is a sensitivity test, without a statistical coverage claim.

* The last two registered Level 4 area estimates are 8585.41 and 8588.00 square light ticks. The lowest three modes contribute 0.00445% and 0.05795%. Removing their contributions gives products 1.01763 and 1.01740. On Level 3 the last estimate draws 9.55% from the low triplet.
* The final registered Level 4 product is 1.01915. Moving every peak by one bin gives 1.01557 to 1.02273. Using φ² gives 1.01940. The coarsest pair misses by 16%. None of these estimates proves exact roundness.
* On a smooth two-sphere the [Hersch inequality](https://www.bourbaki.fr/TEXTES/Exp1244-Franz.pdf#page=12) bounds the first positive scalar eigenvalue times area by 8π, with equality on a round sphere. It concerns the **lowest** mode. The three calculated Level 4 products are 0.99022, 1.01998 and 1.04377. The first measured peak alone gives 0.99179 (0.98827–0.99532 under a one-bin change). The mean above 1 presents no violation. Transferring the inequality from a smooth surface to this finite instrument would require a separate proof.

## Which premise would turn this into Λ?

Write τ for the distance light travels in one proper tick, B for physical area, d = B − τ²A and e for the integrated shape, beam and stress correction in the [closed-surface identity](../vacuum_source/README.md). With ΛB = 12π + e the [checked implication](Spectrum.lean) is

    A (3 mean(z) − Λ τ²) = 12π (I − 1) − e + Λ d.

The comparison measures I. Even a perfect intrinsic spectrum leaves d and e unconstrained. In the [two vacuum controls](../vacuum_source/README.md#constructed-controls-with-area-4π), the equatorial sphere in de Sitter and the sphere in the product geometry have identical round metrics and hence identical scalar spectra. At radius R they give Λ = 3/R² and 1/R² respectively. A normal light response separates them. This is why the spectral comparison alone cannot give the [Level 202 amplitude](../static_cap/README.md).

[OpenWave M8](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#mit-m8) received credit for independently confirming its specified spectral seed. This test finds an approximate, split signal whose dependence on window and enrolment is measured. No bound transfers it to the Level 202 vacuum reading. The [maintainer's premise test](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) still leaves OW-28 open.

## Replay

From the repository root with the research environment and assertions enabled, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.spectral_area
d=model/candidate_laws/reciprocal_seam/openwave/row_28/spectral_area
python3 -B -m "$m.read"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Spectrum.lean")
~~~

The record includes the release manifest digest, archive digests, weighted trace, thresholds through the linked design, selected bins and numerical mode checks. The tests compare the recurrence with an independent rational seam-by-seam evolution.
