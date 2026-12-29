# Can missing alignments be recovered from reports?

[Janus Echo](README.md) is an experimental relative of Janus, the reference candidate. The final law remains open. The [clock test](CLOCK.md) failed when a single home ran ahead and the detector ignored the shift. Reanalyse the same 128 complete Echo runs after that finding. Reserve the filter and predictions below before scoring the masked windows.

## 2b · Clock alignment

Use the two disjoint patches within four contacts of 0 and 58. Retain the grouping and the detector masks. At each patch give each home a separate window of six words. Its starting index is a hidden common choice from 1 through 5 plus a hidden offset of zero or one per author. Vary the two starts over all residues as in the clock test. Choose the individual offsets by indexed independent streams. Remove all timestamps, first deliveries and sender addresses. Preserve order within each stream of requests from the same contact. Give the alignment procedure only the first three own and incoming request triples per home. Exclude all signs.

Try all relative lags from −2 to 2 on each directed comparison. Require exact agreement on their overlap. Keep only unambiguous reciprocal matches with positive round trip and an integer half difference. Infer a relative offset from the half difference assuming equal transit in both directions. Check all cycles and reject disconnection, ambiguous or inconsistent assignments. Compare all inferred links and differences against the withheld chart and offsets. Keep every failure.

## 2a · Field prediction

Align to the latest starting home in each patch. Give the phase reader just the first two aligned pairs. Test the next three, which fit even when one home starts one entry earlier. Include quiet cases. Check the offset modulo five on active windows and the inferred difference between patches when both are active. As a control ignore the inferred offsets. Predict exact forecasts for correctly aligned windows and some failures for the control. This tests matching records inside each patch. It gives no absolute rate and requires a separate check of the symmetry assumption.

## Mask correction before any score

The first run stopped at the first mask lookup. The ten-author vector lies within four contacts. Its companion needs four more homes at distance five from each centre. Thus the original two-channel test on the unaugmented patches is undefined.

Keep the two radius four patches for a separate, one-channel check. Give the detector four consecutive first components and check the fifth. For the planned two-channel comparison, add only 40, 41, 48, 50 to the patch around 0 and 53, 54, 65, 66 to the patch around 58. These two extended patches of 33 remain disjoint. Make both comparisons on every planned start with the same offsets. Keep every rejection and score the aligned and unaligned controls separately.

## Resolving ambiguity around cycles

The original reader rejected 8 and 6 paired windows and 8 and 5 single windows for ambiguous links. Retain the complete initial counts. Try a second rule on the same data, then test on 64 new Echo starts at seed 14389000. Set the same hidden offsets by index within this new series.

Keep the links with a single reciprocal match. Require them to span the patch and agree on every offset difference. For each ambiguous link require a unique pair of lags compatible with that difference and unused incoming streams. Reject any remaining tie or inconsistency. Keep the same three question triples and the same withheld sign forecasts. Expect all accepted windows to align and predict exactly. Report coverage separately. Verify all new authored words independently with the Collider.
