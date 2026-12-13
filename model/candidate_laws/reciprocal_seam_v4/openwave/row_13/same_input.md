# Can both phase scores miss a split of the very same launch?

**Yes.** For every calibration within the stated error bounds, some pure compact launch has exactly the same two mean scores as its own output conditioned on a recorded separation at count 20. The launch can depend on the calibration. There is no need to choose a separate mixture of split controls.

[Proof checks](test_same_input.py) · [Frozen scores](phase_witness.md) · [Free ports](../row_15/phase_price.json) · [Flagged ports](split_phase.json) · [Flag implementation](split_phase.py)

## The comparison

Use the [signed ten](escape.md#one-launch-and-one-release) from holder 1557806156 to 1557806862, including its moving companion and electric writes. Keep the zero exterior, parked faces and matched continuing counts including waits. This is a simulated follow-up on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

Prepare the normalized real combination

    t = N_A + p P_A + q P_C,            .15 ≤ p ≤ .35,   −1 ≤ q ≤ −.8.

The letters include the compensating tenth member. The relative signs require coherent preparation in this fixed inventory. On one set of copies measure each [frozen phase score](phase_witness.md#what-to-record) on the compact input. They use maximum delays of 8 and 20 four-count sweeps. On fresh copies let five sweeps pass. Record just the following joint flag while preserving the alternatives within a successful report.

* At least one vacancy separates the fourth and fifth charged members, with zero cut there.
* Each side passes the three-colour alternating test.
* The squared cut sum exceeds 12.

Then read the same scores from the successful outputs, keeping the flag frequency separately. This selection covers 9,324 address patterns before the colour test. It differs from the sixteen prepared splits at squared sum 12 that the scores were designed to distinguish. No earlier split is monitored.

For the nominal ports take p = .248672833 and q = −.885579209. The flag probability is approximately .039804763. The compact scores are .004680220 and .004289014. Each differs from its own conditional score by less than 10⁻¹¹ on the rounded data. This example locates the effect. The existence proof below allows larger calibration errors.

## A simultaneous zero with a nonzero flag rate

Use the three real coordinates of t above. Let Xⱼ be the compact score matrix, B the flag effect pulled back to release and Tⱼ the score numerator after the flag, with j = 8,20. A compact score equals tᵀXⱼt / (tᵀt). The conditional score equals tᵀTⱼt / (tᵀBt). The matrix B has nominal bounds .019 I < B < .10 I by exact principal minors. Thus the denominator survives the errors below. Equality is equivalent to

    Fⱼ = (tᵀ Xⱼ t)(tᵀ B t) − (tᵀ Tⱼ t)(tᵀ t) = 0.

Consider the two continuous functions 3F₈ − 5F₂₀ and F₈ on the rectangle. Each restricts to a polynomial of degree at most four along an edge. Reparameterize a varying edge coordinate by z from zero to one. Evaluate at z = 0, 1/4, 1/2, 3/4, 1 and solve exactly for the five coefficients of the basis choose(4,k) zᵏ(1−z)⁴⁻ᵏ. These basis functions are nonnegative and sum to one. The rational check gives the following bounds along the **entire** edges.

| Function | Lower coordinate edge | Upper coordinate edge |
|---|---:|---:|
| 3F₈ − 5F₂₀ | p = .15, below −.0000815 | p = .35, above .0000815 |
| F₈ | q = −1, below −.0000144 | q = −.8, above .0000144 |

The signs persist under calibration. By the Poincaré–Miranda theorem the two functions vanish together somewhere inside. Equivalently subtract the vector of those functions from the coordinates and project back onto the closed rectangle. Brouwer gives a fixed point. The inward edge signs exclude the boundary, so projection is inactive there and both functions must vanish. This forces F₈ = F₂₀ = 0.

## Error budget and scope

All matrix bounds here concern real input coefficients. Reconstruct Xⱼ by symmetrizing the calibrated quadratures 2P−1. An absolute error of 10⁻⁷ per free port gives at most 6 × 10⁻⁷ in operator norm on three real coordinates. For the flag and each joint flag-plus-port probability, use the three diagonals and the equal sums of two inputs. Subtracting the diagonal midpoint from an equal-sum rate gives the real off-diagonal entry. At 10⁻⁹ error per raw probability that costs 2 × 10⁻⁹ per off-diagonal, hence at most 5 × 10⁻⁹ per matrix by a row sum. Each signed numerator uses twice the joint probability minus the flag probability, costing at most 15 × 10⁻⁹. The absolute normalized score weights sum to one in each bank.

The true compact score has norm at most one. Using the nominal bound on B and ‖t‖⁴ < 4.51, the error in either Fⱼ is at most

    4.51 [(.10)(6 × 10⁻⁷) + 5 × 10⁻⁹ + 15 × 10⁻⁹].

Even eight times this allowance is below .000004. These are absolute accuracy assumptions including preparation and phase calibration, with common linear operations across inputs. They are not attained sampling precisions.

Each randomized score has binary outcomes, so its identical mean also means identical marginal outcome probabilities. This does not assert equality of the separate delay records, a joint distribution of other measurements, or the complete phase spectra. The flag itself records the separation. The two scores alone cannot certify that a compact launch stayed intact. The [revised comparison](split_phase.md#a-revised-comparison) uses different weights calibrated on these split families.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_same_input"
~~~
