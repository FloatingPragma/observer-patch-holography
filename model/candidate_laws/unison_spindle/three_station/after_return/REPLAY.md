# Reproduce the return comparisons

## 1 · Custody and preparations

Start with the [published L3 release and file pins](../../seal_survey/REPLAY.md).
Spindle manifest SHA-256
`92e95bed8ccff42a29c2eee054c04fc66aef67668d9d02801d6e5ce7fa78e9e9`.
Use the [prior 000, 100, 110 and bypass pilots](../REPLAY.md)
from L3-1804. No time extension, pulse or hand substitution
is used. Every local preparation here executes the pinned
Collider forward pass and Spindle link, hand, consent, comparison
of legal schedules and versioned delivery.

| New runs | Intervention | Record |
|---|---|---|
| Three on L3-1804 | Repeat the two routes and a blank with fresh meters | [Manifest](manifest.json) and [versions](runs/) |
| Two per public start | Retain or swap two opening errors on label 2 | [Manifest](early/manifest.json) and [versions](early/runs/) |
| Four on L3-1804 | Three routes and an independent repeat of the shortest | [Manifest](stress/manifest.json) and [versions](stress/runs/) |

There are 15 complete new settlements on four matched starts.
The eight early runs end at 316, 112, 259 and 272 in pairs.
All seven other runs end at 316. Loop and close errors are
redrawn from independent streams. The [law](../../../unison_loom/law.py)
does not feed these errors back into the active dynamics.
The original draws are still consumed to keep the other inputs
in place. Every analog reading passes through the actual version
commitment. Reader inputs come from verified receiver deliveries.
Seeds, file hashes and interventions belong to the audit.

The checkout has the complete transaction and version files
for each new run, the two [local report sets](local.npz),
[masked input and predictions](predictions.npz), four early
sets in [early](early/), [selected rank measurements](stress/vectors.npz)
and [tracked](stress/shell.npz) and [other](stress/other.npz)
aperture readings. The full analog pass files remain with
the local runs. Their hashes are in the manifests. From a
checkout alone the tests verify the saved transaction histories,
seals from stored active roots, local projections, volume bounds
and detector statistics. Reconstructing the roots from all
analog readings or scoring all distant meters requires those
files or a complete regeneration.

## 2a and 2b · Commands

Use the repository environment with Node, the pinned Collider
checkout `LDC`, released L3 parent `L3` and a new empty directory
`OUT`. The first two commands after the assignments regenerate
the pilot series. Use the existing original runs instead when
available. The readers replace the named reports in this tree.
Numerical libraries can change the analog results. Keep each
matched family together. Comparing the exact stored dyadic
matrices requires the original pilot files.

~~~sh
p=model.candidate_laws.unison_spindle.three_station
m=$p.after_return
f=model/candidate_laws/unison_spindle/three_station
python -m "$p.settle" "$LDC" "$OUT/settlements"
python -m "$p.settle" "$LDC" "$OUT/bypass" --bypass
python -m "$m.confirm" "$LDC" "$OUT/fresh"
python -m "$m.listen" "$OUT/settlements" "$OUT/fresh"
python -m "$m.blind" "$OUT/settlements" "$OUT/fresh" "$L3"
python -m "$m.early.start" "$LDC" "$L3" "$OUT/early"
python -m "$m.early.score" "$L3" "$OUT/early"
python -m "$m.stress.settle" "$LDC" "$OUT/stress"
python -m "$m.stress.rank" "$OUT" "$OUT/stress"
python -m "$m.stress.shell" "$OUT" "$OUT/stress" "$OUT/fresh"
python -m "$m.quadratic.certify" "$OUT/settlements"
python -m pytest -q "$f"
(cd Lean && lake env lean "../$f/after_return/stress/Return.lean")
~~~

The [return work calculation](../cycles/README.md#replay)
uses original deliveries alone. The [late forecast](early/README.md#the-late-precision-failure)
reports the public and local outcomes separately.
