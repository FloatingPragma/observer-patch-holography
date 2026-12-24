# Can the two sign predictions survive fresh preparations?

The 192 level 2 preparations used for the [depth comparisons](DEPTH.md) have already served other tests. Use only new bookings in this check. Both hands belong to the native Unison family. The final law remains open.

## 1 · Substrate

Freeze the reader at the initial PR revision. Use 64 additional paired level 2 bookings with seeds 22431002 through 22494002 in steps of 1000. Require consent and complete delivery on every booking of both laws. Use receivers 0 and 319. Reject any mismatch of the ordinary packets across hands. Retain all moving readings through the first 52 reports as before. No stopping based on the results.

## 2a · Observer measurements

Repeat the [path](DEPTH_PLAN.md) and [reciprocal network](PASSIVE_PLAN.md) comparisons without changing the predictions, weights, calibration allowances, thresholds or numerical tolerances. Use only the new panel to group observations. For each hand, report the smallest path margin and largest native deviation, the network margin and its native deviation. Retain a class as unresolved if its respective comparison fails to exclude it. Include the native check even if a competing model is excluded.

## 2b · Shared evidence

This checks the two explanations of the existing instruments on a fresh population of settlements. Neither the instrument design nor its calibration is inferred by this test. Weak connections, changing phase references and summed readouts remain separate possibilities.

## Results

All 128 settlements reached consent. Both receivers had matching active histories on each law. At matching bookings all ordinary readings agreed between the laws. Each law gave 116,447 moving signs at 6,577 ordered pairs. The maximum discrepancy in the two amplitude calculations, expressed as a probability bound, was below $1.47\times10^{-8}$.

| Law | Smallest path margin | Largest native residual on paths | Network margin | Native residual on networks |
| --- | ---: | ---: | ---: | ---: |
| Spindle | 30.428 | 0.373 | 4.392 | 0.263 |
| Loom | 29.822 | 0.438 | 4.313 | 0.125 |

The least favorable path margin occurs at two layers for both hands. Both tests exceed 1.859. Neither native reading exceeds its limit of 2.252 on paths or 1.950 on networks. These numbers compare weighted predictions in the units of the [detector test](DEPTH.md). They give no estimate of a physical depth. The [weak coupling counterexample](DEPTH.md#why-a-finite-archive-cannot-settle-the-large-screen-question) applies to both sets of preparations together.

The new Spindle manifest has SHA-256 `8876e16cd235db218f64656f38a6ee81de7d25a62b3b03887bcf57f50f05b55f`. The matched Loom manifest has SHA-256 `344376d31e90708983d03cf3778109611b2c293dad413778d6051d4b5f8ee9a7`. The [reader](measure.py) checks the canonical files and receipts as on the first panel. Follow the [replay instructions](README.md#replay) with a new directory.

~~~sh
f=model.candidate_laws.unison_spindle.separated_charge
python -B -m "$f.replay" "$NEW" "$COLLIDER" --confirmation --workers 4
python -B -m "$f.depth" "$NEW" --confirmation
~~~
