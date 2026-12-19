# Reproduce the comparisons

## 1 · Original records

Set `L3` to the [archive directory](../seal_survey/REPLAY.md)
for the four unpulsed Spindle deliveries. Manifest SHA-256
`92e95bed8ccff42a29c2eee054c04fc66aef67668d9d02801d6e5ce7fa78e9e9`.
The [loader](../seal_survey/larger.py) verifies the files and both
receiver histories. One active write at its own origin corresponds
to $\pi/(6\log3)$ modular units under the Spindle reference. A
reconstructed transaction order and a delivery lag do not set
elapsed times between neighbouring appointments.

## 2a · Complete controlled histories

The [driver](settle.py) takes the pinned Collider forward kernel
at `1510d6f5e11f963990f80451bf813f30eab4ccac`. The [ordinary
Spindle implementation](../law.py) runs the full hand, link,
electric update, measurements, second legal service order,
consent and delivery for every arm. The same preselected setting
always maps an opening noise $x$ to
$\Phi^{-1}((\Phi(x)+d)\bmod1)$ using the standard normal CDF.
Each fixed rotation preserves the Gaussian marginal. These
fractions were chosen using the original quantiles, so the
comparisons are interventions at known inputs.

| Origin | Active label | Edge | Shift |
|---|---:|---:|---:|
| 494 | 199 | 1722 | 1/2 |
| 506 | 200 | 809 | 1/2 |
| 500 | 201 | 135 | 9/32 |
| 494, first control | 199 | 323 | 1/4 |
| 494, second control | 200 | 323 | 1/4 |

The first three are varied independently. The fourth is applied
to all eight arms in the second series, the fourth and fifth
to all eight in the third. No setting prescribes a load or
meter answer. The [reader](read.py) checks the declared changes
against every opening ordering and independently unpacks each
branch at 494, 506, 500, 0 and 1279. The random stream and
its intervention audit are excluded from the observer readings.

The [first](settlements/manifest.json), [second](bypass/manifest.json)
and [third](double/manifest.json) manifests bind all three
files per branch. The checkout includes every transaction stream,
version file and the five [angular cuts](angles.npz). Rebuilding
the full analogue arrays and active roots requires the full run.
The original and unmodified regeneration share identical
transaction bytes. As in the [platform check](../seal_survey/REPLAY.md#how-far-does-a-fresh-execution-agree),
the regenerated analogue values and signs can differ. Do not
attach a regenerated opening to the original angular fit. The
particle readings, kinetics and directional comparisons use the
original deliveries alone.

## 2b · Commands

From the repository root use the model environment, Node and a
Collider checkout containing the pinned revision. Use an empty
`OUT` directory. Commands replace their named reports. The
manifest audit entries are in time order within each write's
settings. Certify the saved bytes only on the original platform.
On other platforms keep the regenerated series together.

~~~sh
m=model.candidate_laws.unison_spindle.three_station
p=model/candidate_laws/unison_spindle/three_station
python -m "$m.routes" "$L3"
python -m "$m.directions" "$L3"
python -m "$m.current" "$L3"
python -m "$m.test_current" "$L3"
python -m "$m.matter.tracks" "$L3"
python -m "$m.matter.test_tracks" "$L3"
python -m "$m.kinetics.read" "$L3"
python -m "$m.force" "$L3"
python -m "$m.test_force" "$L3"
python -m "$m.spread"
python -m "$m.settle" "$LDC" "$OUT/settlements"
python -m "$m.read" "$L3" "$OUT/settlements"
python -m "$m.settle" "$LDC" "$OUT/bypass" --bypass
python -m "$m.read" "$L3" "$OUT/bypass" --bypass
python -m "$m.settle" "$LDC" "$OUT/double" --bypass --bypass
python -m "$m.read" "$L3" "$OUT/double" --bypass --bypass
python -m "$m.aperture" "$L3" "$OUT"
python -m pytest -q "$p"
(cd Lean && lake env lean "../$p/Transit.lean")
~~~

[Return and controls](README.md) · [Travel bounds](TRAVEL.md)
· [Clock and particle comparisons](CURRENT.md)
