# Checking the timing and signal results

Use the [Thread environment](../REPLAY.md) from the repository
root. The original receipts require NumPy 2.3.5 and the same
numerical platform. Run the [original forward checks](../seat_wave/REPLAY.md#first-departures)
to regenerate the two complete ordinary settlements. The
[packet extractor](packet.py) repeats a full late service order
for each, checks its full digest and both receiver seals and
then restricts receiver 0's delivery.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.unison_thread.seat_clock
d=model/candidate_laws/unison_thread/seat_clock
w=$(mktemp -d)
python -m "$p.packet" "$w/ordinary"
for n in 1963001 1973001
do
  cmp "$d/view/L3-$n.npz" "$w/ordinary/L3-$n.npz"
done
python -m "$p.pulse" ../large-defect-collider "$w/pulse"
for name in 00.npz 10.npz 01.npz 11.npz manifest.json
do
  cmp "$w/pulse/$name" "$d/pulse_view/$name"
done
~~~

The ordinary columns are a JSON prefix with recorded words,
peer lists `lab`, opening reports `lo` and `hi`, and hand signs.
No seed enters the clock forecasts. The order readers also use
the [97-write extracts](../seat_wave/REPLAY.md) of the same
histories to complete the central brackets. These reports are
derived from sealed histories. The prefixes have no separate seals.

The [pulse runner](pulse.py) uses the pinned Collider and a
complete second execution of each arm through consent. It
uses Thread's actual trigger with the native offer exchange
and meter settings. Retain all three incident opening pairs
and closing readings, all three ring reports, local appointments,
words and signs at 0, source settings at 543, and the hand
route from 1194. The training arms include the reported
transfer gains at all edges. Full digests and both seals are
in the [manifest](pulse_view/manifest.json). Regeneration
checks the complete records, including suffixes after the
common detector window.

## Verify the readings

~~~sh
for m in clock radial support signal slack motion
do
  out=$m
  if [ "$m" = clock ]; then out=results; fi
  python -m "$p.$m" > "$w/$out.json"
done
python -m pytest -q -W error "$d" "$d/../seat_path" "$d/../seat_hands" \
  "$d/../seat_radar" "$d/../seat_dimension" "$d/../seat_reunion"
(cd Lean && lake env lean "../$d/Allowance.lean" &&
  lake env lean "../$d/../seat_radar/Brackets.lean" &&
  lake env lean "../$d/../radial/Radar.lean" &&
  lake env lean "../$d/../clock_past/Dimension.lean")
~~~

The tests compare derived readings with tolerances, check two
sign computations, repeat the excluded unit-budget cases by
a second subdivision and check every leg of the saved placement.
The [reunion replay](../seat_reunion/README.md) also regenerates
the complete changed arm from initialization.

`python -m "$p.slack" "$w/placements.npz"` repeats the optional
linear searches. A different solver can return different
placements. The certificate uses integral microticks for the
two optical coordinates on each exceptional path, keyed by
opening and zero-based index among the selected trajectories
ordered by initial hand address. All other trajectories have
explicit stationary placements. The check on the [saved
coordinates](placements.npz) requires only integer comparisons
after the observations and paths have been read.
