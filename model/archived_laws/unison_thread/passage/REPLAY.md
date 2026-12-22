# Reproduce the ordinary measurements

Use the [Thread environment](../REPLAY.md) in the repository root.
NumPy 2.3.5 and the pinned Collider source in the sibling checkout
were used here. [settle.py](settle.py) calls [run.one](../run.py)
for every booking. It checks every pass, the second legal order,
both complete deliveries, all archives and their seals. The [first manifest](view/manifest.json) and [second manifest](phase_view/manifest.json)
bind the original files. Exports retain the **matching prefixes** after
full verification, one common copy for each run. They omit the
seeds in decoder inputs and cannot independently certify later
settlement without the full run.

~~~sh
set -e
p=model.candidate_laws.unison_thread.passage
d=model/candidate_laws/unison_thread/passage
work=$(mktemp -d)
python -m "$p.settle" run ../large-defect-collider "$work/first"
python -m "$p.settle" export "$work/first" "$work/view"
diff -qr "$work/view" "$d/view"
python -m "$p.settle" phase-run ../large-defect-collider "$work/second"
python -m "$p.settle" phase-export "$work/second" "$work/phase_view"
diff -qr "$work/phase_view" "$d/phase_view"
~~~

For the sign and meter comparisons from the included exports

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.read" > "$work/results.json"
python -m "$p.meter" > "$work/meter.json"
python -m "$p.cross" > "$work/cross.json"
python -m "$p.phase" --blind > "$work/calibration.json"
python -m "$p.phase" > "$work/phase.json"
python -m "$p.rate" > "$work/rate.json"
python -m "$p.work" > "$work/work.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/PathWork.lean")
~~~

Compare to the correspondingly named files here. Numerical tests
allow for rounding in eigenvectors and linear algebra. The blind
file contains the probabilities of a positive sign under each
comparison, including `p` for the meter estimate. The sign file
adds outcomes, scores, start and panel totals. `j` is the detector
and `t` its active label. The movement evidence for each sign can
be regenerated with `read.select`. The results of [guided trips](../turnaround/README.md)
never enter the random-sphere scores.
