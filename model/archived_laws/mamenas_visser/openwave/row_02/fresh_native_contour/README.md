# Fresh closed-contour decisions at the archived lender gates

Two native lend-and-return comparisons use the level-13 sphere run dated 2026-11-29. The first targets 185/8 and closes the triangle through 185/3 and 185/9. The second targets 1642/10 and closes it through 1642/0 and 1642/11. The degenerate control targets 185/0 and closes through 185/7 and 185/10. The frozen geometry rule uses the first all-clear triangle in address order after excluding the previous calibration neighbours. It uses the archive's sector records and internal contacts. Each new neighbour starts in its own recovered raw archived orbital. [Frozen geometry and rejection rules](DESIGN.md) · [Authenticated lender inputs](../native_lender_calibration/README.md)

A retained gateway sign is followed by the three booked native comparisons around each triangle. Each sign uses the square norm of the actual preceding branch after the registered comparison. Both outcomes, including complement reads and unavailable refunds, are booked. The computed conditional plus probability ranges from 0.25 to 0.918 at the first live gate and to 0.861 at the second. The test recomputes every decision with its own state and conditional history. It does not reuse the archived signs as prescribed drives. A separate ordinary product delivery run keeps its own sign histories and preserves the original address. [Computed protocol and complete counts](records.json.gz)

## Signed response

The signed receiver keeps its four-turn clock settings fixed. It compares a cold circular probe with the conjugate upper probe. The orbital component changes sign under this comparison. The surviving two-placement fractions are 0.476257 and 0.395418 on the computed live laws, including rejection when the mark leaves the gateway. The seeded readout gives an orbital quadrature of 0.012776 to 0.013098 at the first live gate and 0.036139 to 0.036504 at the second. The charge-only component is exactly zero in the computed law. The corresponding seeded estimates span −0.000293 to +0.000075 with simultaneous clock and counting radius below 0.003253. These are unconditional signed quadratures with the complement retained.

The same response instrument resolves the supplied positive and negative one-gap scalar phases. Their charge-only quadratures have magnitudes about 0.059 at the first gate and 0.048 at the second. Writing the charge address makes the exact odd response zero. The degenerate gate lacks an independently measurable bias orientation and supplies a full unoriented trace. The real comparison law propagates conjugate preparations into conjugate branches at every freshly selected history. Hence the odd orbital part cancels in their signed average. The sensitivity control gives a different answer because a scalar phase common to both probes survives this averaging at nonzero real fringe. [Finite implication and falsifier](FreshNativeContour.lean)

## Work and return

A separate cold work acquisition writes the forward location, recomputes the three native triangle signs and opens a refund only when it finds the mark back at the target. Spectrum detectors read both gateway endpoints before and after the loan, at the cut, and after refund. They use the same common local clock and read above the respective cold sector lines. The loan and refund conserve this measured two-end spectrum. The contour instead raises its orbital energy by about 0.4458 and 0.4929 native units per offered start across the two gates. Sampled held-to-terminal differences have magnitude below 0.000211, within the simultaneous radius of 0.024865. The complete simulated outcome law preserves the rung sum on each enacted refund.

About 31.25% of original starts place the mark on a triangle neighbour at the cut, where the original gateway refund is unavailable. The joint records retain the exact neighbours, refusals and returns. The four independent work lots compare the disjoint blank, single and paired offers on this local generator. Their connected work estimates are consistent with zero within 0.198885. They include the internal excitation and make no inference about exchange work across a larger coupled source.

This result identifies fresh native orbital response and bounds a phase common to the two conjugate preparations on the stated receiver. The tested spectators are raw real orbitals. A different experiment could hold a separately enrolled oriented source fixed while conjugating only the probes, then compare source absence and reversal while reading a separate field-work reference. OW-02 requires complete physical rest work on the selected source before its one-anchor comparison. [OpenWave electron criterion](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L102)

## Replay

From the repository root:

```sh
python -m model.candidate_laws.mamenas_visser.openwave.row_02.fresh_native_contour
```

Add `--archive PATH` to authenticate the exact sparse rows against the USB archive. The matrix law uses the earlier lender, handed-contact and archived-orbital routines. The recorded banks are seeded draws of that computed law, and verification compares them against the deposited receipt. Run the finite check from `Lean/`.

```sh
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/fresh_native_contour/FreshNativeContour.lean
```
