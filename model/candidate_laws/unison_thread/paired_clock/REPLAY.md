# Replay the paired clocks

Use the [Thread environment](../REPLAY.md) at the repository root.
We used Python 3.12.6, NumPy 2.3.5, one thread per numerical
library, Node and the sibling Collider at commit
`1510d6f5e11f963990f80451bf813f30eab4ccac`. The service file
digest is in the [original manifest](forecast/manifest.json).
The compact evidence includes hashes of the full home, meter
and version archives for each execution. The commands below
rebuild them in a fresh directory. Budget about 310 MiB plus
working space. The full files are kept separately from this
repository.

## Scores from the compact records

~~~sh
set -eu
p=model.candidate_laws.unison_thread.paired_clock
d=model/candidate_laws/unison_thread/paired_clock
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
python -m "$p.score" | cmp - "$d/results.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Delay.lean" && lake env lean "../$d/Arrival.lean" && lake env lean "../$d/Forecast.lean")
~~~

## Full settlements and independent checks

Continue in the same shell. Use the candidate directory's
locked forecasts as the reference. The first four starts
were specified at `8d7fc0510`. The forecast lock precedes
the sign extraction. The blank control and three follow-ups
were specified at `62f188a45`, `831f24792`, `dad787cd0` and
`cc2085d2a` respectively.

~~~sh
work=$(mktemp -d)
repo=../large-defect-collider
python -m "$p.settle" "$repo" "$work/raw"
cmp "$d/forecast/manifest.json" "$work/raw/manifest.json"
python -m "$p.forecast" "$work/raw" "$work/pred"
diff -qr "$d/forecast" "$work/pred"
python -m "$p.score" "$work/raw" "$work/signs.json"
cmp "$work/signs.json" "$d/signs.json"
python -m "$p.source" "$work/raw" | cmp - "$d/source.json"
python -m "$p.audit" "$work/raw" | cmp - "$d/audit.json"
python -m "$p.blank" run "$repo" "$work/off"
python -m "$p.blank" read "$work/raw" "$work/off" | cmp - "$d/blank.json"
python -m "$p.audit_blank" "$work/raw" "$work/off" | cmp - "$d/audit_blank.json"
python -m "$p.free" "$work/raw" "$work/off" | cmp - "$d/free.json"
for trial in relay detour
do
    python -m "$p.$trial" run "$repo" "$work/$trial"
    python -m "$p.$trial" read "$work/raw" "$work/off" "$work/$trial" | cmp - "$d/$trial.json"
done
python -m "$p.local" run "$repo" "$work/local"
python -m "$p.local" read "$work/raw" "$work/local" | cmp - "$d/local.json"
python -m "$p.mixture" run "$repo" "$work/mixture"
python -m "$p.mixture" read "$work/local" "$work/mixture" | cmp - "$d/mixture.json"
~~~

Each generation uses [the actual service and second replay](settle.py)
from the opening through consent. The [receipt reader](receipt.py)
checks the deliveries before selecting a measurement. The free
comparison uses the final unconditioned writes on the same six
starts. The two route trials add 24 and 144 complete executions.
The [local forecast](LOCAL.md) adds eight renewed readings and
64 full mixture cases (plans at `4353fc71d` and `ad95da662`).
The 246 executions overlap by design.
Comparisons are bytewise in the original numerical environment.
Investigate any mismatch before accepting the results.

The forecast rows give role (0 for A, 1 for M), path index,
origin, receiving analyser, reset and answer labels, L and w.
The final coefficient is the doublet amplitude. Sign strings
follow row order. In [the three-choice output](relay.json) each
local row contains partners, contact words and the active sign,
with zero for no read. The [longer output](detour.json) records
the directed transfers in contact order, the 244 words and sign
and the 247 receipt on its edge with 244. Only contacts in the
past of 244's close enter those transfer lists.
