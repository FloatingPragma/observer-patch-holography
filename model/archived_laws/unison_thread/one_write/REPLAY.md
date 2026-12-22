# Repeat the Thread travel tests

Use the [Thread environment](../REPLAY.md) at the repository root. The recorded runs used Python 3.12.6, NumPy 2.3.5, SciPy, Node and the sibling Collider commit `1510d6f5e11f963990f80451bf813f30eab4ccac`. The runs verify the service file against its digest before executing the active passes. Allow about 630 MiB for the compressed archives plus working space. No AWS job is needed.

* `1cbdc1c7d` fixes the controlled circuit. `e2350e873` fixes the ordinary starts. `058fe5a3e` records the original choices before interventions and calibration on those eight starts.
* `88cd38625` specifies the all-ring follow-up. `c20c9d864` specifies the extended interventions including the retrospective check at 309.
* `dbbce7024` predicts the larger comparison. `9b4cc53c2` pins the selection. `0958aa7ae` records that result and specifies the altered meter test.

Each full settlement writes the home journal, pass readings and version archive. The compact evidence tracks the file digests and receiver commitments. The hand tracer uses appointment order and contact words. The numerical travel and conditional probability calculations use delivered readings. They do not replace execution of a single active pass.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
d=model/candidate_laws/unison_thread/one_write
p=model.candidate_laws.unison_thread.one_write
repo=../large-defect-collider
work=$(mktemp -d)

check_reader() {
    saved=$1
    module=$2
    shift 2
    python -m "$p.$module" "$@" > "$work/$saved.json"
    cmp "$d/$saved.json" "$work/$saved.json"
}
python -m "$p.settle" "$repo" "$work/raw"
cmp "$d/manifest.json" "$work/raw/manifest.json"
for name in read scale travel audit
do
    check_reader "$name" "$name" "$work/raw"
done

python -m "$p.ordinary" run "$repo" "$work/ordinary"
cmp "$d/ordinary.json" "$work/ordinary/manifest.json"
check_reader selection ordinary select "$work/ordinary"
check_reader natural_audit natural_audit "$work/ordinary"
python -m "$p.mirror" "$repo" "$work/mirror"
cmp "$d/mirror.json" "$work/mirror/manifest.json"
check_reader outcomes outcomes "$work/ordinary" "$work/mirror"
check_reader full full "$work/ordinary"
python -m "$p.remote" run "$repo" "$work/ordinary" "$work/remote"
cmp "$d/remote.json" "$work/remote/manifest.json"
check_reader remote-results remote read "$work/ordinary" "$work/mirror" "$work/remote"

python -m "$p.large" run "$repo" "$work/large"
cmp "$d/large.json" "$work/large/manifest.json"
check_reader chosen large select "$work/large"
python -m "$p.large" mirror "$repo" "$work/large-mirror"
cmp "$d/large-mirror.json" "$work/large-mirror/manifest.json"
check_reader large-results large read "$work/large" "$work/large-mirror"
python -m "$p.fork" "$repo" "$work/fork"
cmp "$d/fork.json" "$work/fork/manifest.json"
check_reader past past "$work/large" "$work/fork"
check_reader distinguish distinguish
check_reader location locationpython -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Bound.lean" && lake env lean "../$d/Fork.lean")
~~~

All 51 preparations are counted once. There are 12 controlled circuits, eight free L2 starts and 24 repeats, one free L3 start and three offer repeats, and three meter controls. Each gets an independent service-order replay. The original three interventions at 216 also enter the larger table. They are counted only once.
