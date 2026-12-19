# Repeat the first-turn and waveform tests

Run from the repository root in the Thread environment. Byte
comparisons assume matching numerical libraries. The forecast
screens, including the empty list, can be repeated independently
of the loop answers. The raw-data replays require Node and the
Collider checkout with the commit in [the manifest](wave/manifest.json).

## Compact copies

~~~sh
set -e
p=model.candidate_laws.unison_thread.signs
d=model/candidate_laws/unison_thread/signs
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.select" | cmp - "$d/selection.json"
python -m "$p.priority" | cmp - "$d/priority.json"
python -m "$p.read" | cmp - "$d/results.json"
python -m "$p.check" | cmp - "$d/long.json"
python -m "$p.one" | cmp - "$d/one.json"
python -m "$p.wave_predict" | cmp - "$d/wave/forecast.json"
python -m "$p.wave_score" | cmp - "$d/wave/results.json"
python -m "$p.phase_wave" | cmp - "$d/wave/derotated.json"
python -m pytest -q "$d"
~~~

## Ordinary L2 sphere

~~~sh
python -m "$p.wave_run" ordinary ../large-defect-collider "$work/ordinary"
python -m "$p.wave_run" export "$work/ordinary" "$work/wave"
for f in manifest.json contacts.json first.npz
do
    cmp "$work/wave/$f" "$d/wave/$f"
done
python -m "$p.wave_score" "$work/ordinary" "$work/answers.npy"
cmp "$work/answers.npy" "$d/wave/answers.npy"
python -m "$p.wave_audit" "$work/ordinary" | cmp - "$d/wave_audit.json"
~~~

The [prediction](wave_predict.py) reads only the compact first
export. The [independent audit](wave_audit.py) takes both complete
deliveries and uses its own reconstruction. The forecast accepts
zero swapped edges. There is no altered L2 run.

## Matched L3 interventions

Regenerate the [Compass archive](../compass/REPLAY.md) or give
its existing directory as ref. Each change swaps actual first
offer values and runs the Collider to consent. Each replay checks
all records against an opposite legal service order. The exports
compare both receivers, the orders, contact words and winners
for the entire shared duration. They keep only the readings
required for the paired test.

~~~sh
ref="$work/full"
python -m model.candidate_laws.unison_thread.compass.archive run ../large-defect-collider "$ref"
python -m "$p.extract" "$ref" "$work/closing.npz"
cmp "$work/closing.npz" "$d/closing.npz"
python -m "$p.rerun" ../large-defect-collider "$work/first"
python -m "$p.read" "$ref" "$work/first" "$work/view"
diff -qr "$d/view" "$work/view"
python -m "$p.follow" ../large-defect-collider "$work/second"
python -m "$p.read" long "$ref" "$work/second" "$work/long"
diff -qr "$d/long" "$work/long"
python -m "$p.check" "$ref" "$work/first" "$work/second" | cmp - "$d/shifts.json"
~~~

## Independent calibration replication

Use a fresh destination on the ordinary L2-1602002 opening.
The [forecast](frame.py) reads only the compact electrical inputs.
The calls below compare those with the new settlement before
extracting its answers. Keep the laboratory preparation fixed.

~~~sh
python -m "$p.frame_run" run ../large-defect-collider "$work/replica"
python -m "$p.frame_run" first "$work/replica" "$work/frame"
for f in manifest.json contacts.json opening.npz
do
    cmp "$work/frame/$f" "$d/frame/$f"
done
python -m "$p.frame" | cmp - "$d/frame/forecast.json"
python -m "$p.frame_run" answers "$work/replica" "$work/frame/answers.npy"
cmp "$work/frame/answers.npy" "$d/frame/answers.npy"
python -m "$p.frame" score | cmp - "$d/frame/results.json"
python -m "$p.frame_guard" | cmp - "$d/frame/guard.json"
~~~
