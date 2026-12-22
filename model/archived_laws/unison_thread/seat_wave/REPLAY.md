# Replay the ordinary and paired wave checks

Use the [Thread environment](../REPLAY.md) from the repository
root. The byte digests require the original NumPy 2.3.5 and
compatible numerical libraries. A different matrix implementation
can change a floating-point entry and hence the seal. A changed
digest is a different run. Keep it separate. The portable extracts
below support independent calculations on the archived values.

## Ordinary records

* The [earlier three deliveries](../seat_stress/view/manifest.json),
  [first replication](receipts.json), [forecast comparison](validation.json)
  and [sequential comparison](sequential.json) give the 18 histories
  used in the [electric study](README.md). The
  [projection archive](readings.npz) includes the five-component
  projection, oriented incidence and edge addresses. For each start,
  keys ending in `_opening`, `_transfer` and `_loop` contain Y, J
  and H in label order. The last is the signed measured impulse.
  The `_covariance` array gives Q for H.
* The [mixture test](MIX.md) uses three further
  [fresh histories](mixture.json). In [measurements.npz](measurements.npz)
  each `_head` is a JSON comparison prefix through 24. The other
  arrays contain first offer differences, appointment orders and
  the actual measured loop traces through 24. Only words and orders
  through 23 and first contrasts enter the forecasts.
* The [alternative hand rule](shuttle.json) uses four of the same
  starts. [Compare](compare.py) executes Shuttle and checks its
  independent replay and both deliveries against the corresponding
  Thread measurements. Changed hand reports and seals are expected.

The [receipt generator](settle.py) runs every pass through the
pinned Collider, matches a second complete legal service order
and audits commitments. The readers regenerate those deliveries
from initialization with the latter order and check the entire
record digest and both local seals. Neither control forecasts
nor conditional equations serve as evidence of further runs.

~~~sh
d=model/candidate_laws/unison_thread/seat_wave
p=model.candidate_laws.unison_thread.seat_wave
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Impulse.lean")
for t in read forecast sequential impulse potential mix combine
do
  case "$t" in
    read) out=results ;;
    sequential) out=filter ;;
    combine) out=combined ;;
    *) out=$t ;;
  esac
  python -m "$p.$t" | cmp - "$d/$out.json" || exit 1
done
~~~

## First departures

The [four further deliveries](LAUNCH.md) have separate plans
for [L2](LAUNCH_PLAN.md) and [L3](LARGER_PLAN.md). The
[extracted reports](launch_reports.npz) have SHA-256
`09c13f75a9454b3339f8d2017a93bbf16df7504c3c7a59de4a36eea9a99708d5`.
For each start, `_prior` contains comparison words through
the planned limit or the penultimate active write, whichever
comes first. The `_through` prefix extends that by one write.
The other arrays give actual appointment orders, first offer
differences and loop readings. They include the unscored
labels after the numerical stop.

The independent reader uses the archived stopping points and
a separate probability integral. The primary reader checks the
entire deliveries and recomputes the stopping points. Record
changes in numerical libraries if the stop changes.

~~~sh
set -e
w=$(mktemp -d)
python -m "$p.launch_check" | cmp - "$d/launch_check.json"
python -m "$p.settle" ../large-defect-collider --launch | cmp - "$d/launch_receipts.json"
python -m "$p.settle" ../large-defect-collider --larger | cmp - "$d/larger_receipt.json"
python -m "$p.launch" | cmp - "$d/launch.json"
python -m "$p.launch" --larger | cmp - "$d/larger.json"
python -m "$p.launch_check" "$w/launch_reports.npz"
cmp "$w/launch_reports.npz" "$d/launch_reports.npz"
~~~

## Retention and the second larger sphere

The [retention test](STAY.md) uses the four starts above and
one fresh L3 settlement. The [compact copy](stay_reports.npz)
has SHA-256
`ff12d48fa43daa61bf514c17788feacb8db086cfb5496fa41dcb96bc04812b8f`.
For each start, `_rows` gives the zero-based close, home
and sign. The `_y` and `_stay` outcomes use neighbour
indices 0–2 with 3 for no such destination. The `_closing`
and `_at` arrays contain signed closing readings and slots
at the three prospective receivers. The `_signed` arrays
are the two forecasts. The fresh start also includes the
measured prefix through write 97. The full checks regenerate
complete histories including the unscored suffixes.

~~~sh
set -e
w=$(mktemp -d)
python -m "$p.stay" | cmp - "$d/stay.json"
python -m "$p.coarse" | cmp - "$d/coarse.json"
python -m "$p.settle" ../large-defect-collider --stay | cmp - "$d/stay_receipt.json"
python -m "$p.launch" --repeat | cmp - "$d/repeat_launch.json"
python -m "$p.stay" "$w/stay_reports.npz"
cmp "$w/stay_reports.npz" "$d/stay_reports.npz"
~~~

## Paired records

[Impulses](impulses.npz) holds 160 compact extracts of fully
replayed [census histories](../seat_diamond/README.md). Match the
full digests to that archive. The encoded lower-endpoint words on
4, opening means and loop channels on 5 and signed incidence are
the response data. The prefix digest checks common orders, early
measurements and the unchanged loop meters on 4. Only the complete
histories carry seals. The compact copies are derived data.

## Repeat the Collider runs and extract the columns

Use the pinned Git object in the sibling Collider checkout.
The paired [census commands](../seat_diamond/README.md#reproduce)
regenerate its forward and late orders.

~~~sh
w=$(mktemp -d)
ldc=../large-defect-collider
python -m "$p.settle" "$ldc" | cmp - "$d/receipts.json"
python -m "$p.settle" "$ldc" --reserved | cmp - "$d/validation.json"
python -m "$p.settle" "$ldc" --filter | cmp - "$d/sequential.json"
python -m "$p.settle" "$ldc" --mix | cmp - "$d/mixture.json"
python -m "$p.compare" "$ldc" | cmp - "$d/shuttle.json"
python -m "$p.extract" "$w/readings.npz"
python -m "$p.extract" "$w/measurements.npz" --mix
python -m "$p.pulse_data" "$w/impulses.npz"
for t in readings measurements impulses
do
  cmp "$w/$t.npz" "$d/$t.npz" || exit 1
done
~~~

Tests check report regeneration with numerical tolerances for
derived values. They rebuild the angular basis, compare higher
and lower endpoints, check future masking, independently bound
all excluded frequencies, verify the supplied detector errors
after scoring and recompute the impulse and energy contrasts.
