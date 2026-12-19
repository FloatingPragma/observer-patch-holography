# Reproduce the radial and optical comparisons

Start at the repository root with the [Thread environment](../REPLAY.md).
Use the same pinned Collider kernel and Python environment as the
original run for byte comparisons. The heavy confirmation meter tape
can be regenerated from the pinned simulator. The short run is in
[phase](../phase/manifest.json). The longer one must match the
[confirmation manifest](../confirm_view/manifest.json), SHA-256
`b9349e5d8fc15499c1756bf5178bc742c0ba2f379c0563e6ea096e73d0474490`.
A compact packet alone does not suffice to regenerate every meter.

~~~sh
set -e
d=model/candidate_laws/unison_thread
p=model.candidate_laws.unison_thread
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for panel in phase confirm
do
    python -m "$p.run" ../large-defect-collider "$work/$panel"
done
cmp "$work/phase/manifest.json" "$d/phase/manifest.json"
cmp "$work/confirm/manifest.json" "$d/confirm_view/manifest.json"
for reader in project sky order
do
    for panel in phase confirm
    do
        python -m "$p.radial.$reader" "$work/$panel" "$work/check"
    done
done
for panel in phase confirm
do
    python -m "$p.radial.stations" --archive "$work/$panel" --dest "$work/check"
done
for f in "$d"/radial/observed/*
do
    cmp "$f" "$work/check/$(basename "$f")"
done
~~~

Each export uses `run.receive` on the complete sealed histories,
checks the deliveries at 0 and 1279 and passes the readers the
transaction words and meter reports. The [radial export](project.py)
retains the paired projections for each band. The [sky export](sky.py)
retains the eight meter components and all matched contacts of the
unique vacancy between selected closes. Both include the independent
reduction at the other receiver. The [order export](order.py)
contains the reference labels bracketing every vacancy close.
The [station export](stations.py) checks that file against an
independent traversal of the second receiver's slots, then saves
the two home orders verified in both directions. Floating-point bytes can depend on
BLAS and eigensolver versions. Inspect the manifest, projection
errors and numerical comparisons before interpreting a discrepancy.
The same copies are used to check agreement, never as independent
realizations.

The following section works from the committed projections, words
and [confirmation view](../confirm_view/hashes.json) without a full
simulation. It checks the two independent reductions, regenerates
the numerical results and runs the symbolic metric checks.

~~~sh
set -e
d=model/candidate_laws/unison_thread/radial
p=model.candidate_laws.unison_thread.radial
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.radius" > "$work/limits.json"
cmp "$d/limits.json" "$work/limits.json"
for reader in warped light cones times clock_bound stations tolerance
do
    python -m "$p.$reader" > "$work/$reader.json"
    cmp "$d/$reader.json" "$work/$reader.json"
done
python -m "$p.stations" --followup > "$work/relay.json"
cmp "$d/relay.json" "$work/relay.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Cone.lean" && lake env lean "../$d/Radar.lean")
~~~

[Radial bounds](README.md) · [Moving source](LIGHT.md) ·
[Optical limits](CONES.md) · [Symbolic check](test_metric.py)

The [radial](PLAN.md) and [moving source](LIGHT_PLAN.md) comparisons
were specified before computing their respective scores on these
known archives. The [warped](WARPED.md) and
[light-cone](CONE_PLAN.md) follow-ups use earlier findings.
The additional angular trace, distortion and massive-current
arguments are analytical follow-ups on the same comparisons.
No result here is a fresh blind observation.

[Version timing](TIME_PLAN.md), [contact order](ORDER_PLAN.md)
and [station clocks](STATIONS_PLAN.md) are consecutive tests
on these same two histories. The [long-span and relay
comparisons](RADAR.md) are follow-ups. A replay of the second
step alone verifies the reported extrema and selected witnesses
from the extracted arrays. The first step checks the extraction
against all active appointments at both receivers.
