# Can missing alignments be recovered from reports?

[Janus Echo](README.md) is an experimental relative of Janus, the reference candidate. The final law remains open. The [clock test](CLOCK.md) failed when a single home ran ahead and the detector ignored the shift. Reanalyse the same 128 complete Echo runs after that finding. Reserve the filter and predictions below before scoring the masked windows.

## 2b · Clock alignment

Use the two disjoint patches within four contacts of 0 and 58. Retain the grouping and the detector masks. At each patch give each home a separate window of six words. Its starting index is a hidden common choice from 1 through 5 plus a hidden offset of zero or one per author. Vary the two starts over all residues as in the clock test. Choose the individual offsets by indexed independent streams. Remove all timestamps, first deliveries and sender addresses. Preserve order within each stream of requests from the same contact. Give the alignment procedure only the first three own and incoming request triples per home. Exclude all signs.

Try all relative lags from −2 to 2 on each directed comparison. Require exact agreement on their overlap. Keep only unambiguous reciprocal matches with positive round trip and an integer half difference. Infer a relative offset from the half difference assuming equal transit in both directions. Check all cycles and reject disconnection, ambiguous or inconsistent assignments. Compare all inferred links and differences against the withheld chart and offsets. Keep every failure.

## 2a · Field prediction

Align to the latest starting home in each patch. Give the phase reader just the first two aligned pairs. Test the next three, which fit even when one home starts one entry earlier. Include quiet cases. Check the offset modulo five on active windows and the inferred difference between patches when both are active. As a control ignore the inferred offsets. Predict exact forecasts for correctly aligned windows and some failures for the control. This tests matching records inside each patch. It gives no absolute rate and requires a separate check of the symmetry assumption.
