# Electric work on a prepared pair

**Scope**: Recompute the finite form factor from the three supplied receipts. These are exact-branch numerical probabilities and moments on an archived graph. No physical shots, independently incident wave, elementary running or renormalization calculation enters the result.

## Update and readout

Write D for the matrix taking a voltage to its first minus second endpoint value at each enrolled seam. The [strict repair](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/SPEC.md#L29-L35) writes E′ = E + ΔQ on the oriented seam in units of e/3. Both charges sum to −3, with alternatives (−3,0) and (0,−3), equally weighted after summing both private coin values. Gauss holds on the balanced initial circuit. The source-free face update preserves DᵀE since a face has no boundary divergence. The kick and free propagation conserve Gauss on each word.

Let d be the diagonal degree matrix. Use all nonconstant real solutions of DᵀDφ = λdφ with φᵀdφ = 1. The adjacent product summed over both orientations is 1 − λ = cos q. The four equal intervals of q from zero to π radians per bond contain 12, 28, 25 and 14 profiles. This measures voltage variation over enrolled links. A momentum in laboratory units would require another calibration.

For target (a,b), let c be the mean φ over its three positive compensators. For each record divide integers by 10¹². Subtract the matched omission reading, then take the signed work

    w = −(E_present − E_removed)ᵀDφ / 3.

Gauss predicts x = φ(a) − c and y = φ(b) − c on sharp branches. The omitted group includes its three compensators. In the centred analysis add c to each work amplitude and use φ(a), φ(b) as the point predictions. This changes the physical question. The neutral circuit itself is invariant when the same voltage constant is added everywhere.

For each band sum the squares of untagged w to obtain S. Sum the two sharp squares with weights ½ to obtain I. The independent geometric point normalization G sums (x² + y²)/2. A stored charge location gives the same mean and the same exterior marginal as the unmarked pair. For each other receiver form complex contrasts from the two probabilities using 2p − 1 on each axis. Untagged U and sharp L,R give (U − L)/(R − L) = ½ to within 2 × 10⁻¹⁰, with |R − L| > 0.065.

## Joint return

For each spectator word, let v₀,v₁ be normalized residual radiation vectors with the phase convention of the prepared column. The blank probability is b = ‖v₀ + v₁‖²/4. Set z = 2b − 1. Weighting the two branches by l,r from the sharp work measurements gives blank intensity (l² + r² + 2zlr)/4. Each other channel has (l² + r² − 2zlr)/8. Band sums therefore give total T = I and 2B − T = z(2S − I), where B is the blank work. Check this on the ordinary and quarter-turn analyser without dividing by survival. With z and 2B − T regarded as two-component vectors, their dot product divided by z·z recovers 2S − I. The orthogonal residual is checked by testing both component equations. Add T and divide by two to recover absolute S. A privately marked word forces z = 0 on both axes, so this reconstruction is undefined.

Average the four exterior word combinations equally per receiver. Add powers across receivers before dividing by summed G. The first two tables of [EXPECTED.json](EXPECTED.json) give S/G, ordinary B/I and inclusive I/G for each circuit. [PR.md](PR.md) reports the pooled strengths. The work-weighted and unweighted readings share an ideal analyser. This comparison checks a consequence of that operator, with no independent incident excitation.

## Equations and code

| Operation | Producer | Offline reconstruction |
| --- | --- | --- |
| Gauss preparation, strict words, free propagation, terminal detectors | [acquire.py](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair/acquire.py#L26-L145) | [Input mapping and geometry](headline.py#L15-L45) |
| Weighted same-column return and private mark | [elastic.py](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair/elastic.py#L15-L39) · [balanced acquisition](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/balanced_power/replay.py#L18-L55) | [All phases and channels](headline.py#L48-L74) |
| Signed work, endpoint check, pooling | [Centred comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair/spatial.py#L75-L170) · [absolute calibration](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/spatial_pair/calibrated.py#L9-L20) · [balanced comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/9a5e764c81ccdfe78a813607617a2146da9e7aea/model/candidate_laws/reciprocal_seam/openwave/row_23/balanced_power/check.py#L89-L145) | [Work and alternative returns](headline.py#L77-L139) |

## Resolution

One full division per signed reading contributes at most 2 × 10⁻¹²√210/3 to an amplitude by Cauchy–Schwarz. Each band contains at most 28 profiles, G > 0.01, and both coherent quadratures together have norm above 0.94. Even with amplitudes bounded by two, the sum of squared-work perturbations is below 1.1 × 10⁻⁹ per band. A 10⁻⁶ display allowance covers the corresponding ratios and the smaller joint intensity rounding errors. The script checks agreement of the actual numerical records more tightly, including absolute power relative to G within 2 × 10⁻¹⁰. These tolerances cover the stated numerical comparison only. No interval for a physical experiment, model discrepancy or continuum extrapolation follows.
