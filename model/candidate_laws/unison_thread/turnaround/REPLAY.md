# Replay the guided returns and ordinary examples

Run these blocks in one shell from the repository root, with the
[Thread environment](../REPLAY.md) active. The archive checks used
Python 3.12.6, NumPy 2.3.5, SciPy and pytest. Regeneration also
requires Git, Node and the sibling Collider checkout. Use a fresh
output directory. Byte comparisons target the original numerical
environment. Inspect any difference before using the result.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.unison_thread
d=model/candidate_laws/unison_thread
q="$p.turnaround"
a="$d/turnaround"
work=$(mktemp -d)
~~~

## Recompute from the included records

[prepare.read](prepare.py) checks the [manifest](records/manifest.json),
each set of files, the complete journal and the two receiver deliveries.
[observe](observe.py) verifies the A and B deliveries as well. The
[sign calculation](score.py) conditions on the recorded comparisons
and opening differences through release. The [rate calculation](rates.py)
uses the checked-in [results](results.json) to validate the identities
and limiting probabilities before enclosing both rate sets.

~~~sh
python -m "$q.observe" "$a/records" > "$work/receipts.json"
python -m "$q.score" "$a/records" > "$work/results.json"
python -m "$q.rates" "$a/records" > "$work/rates.json"
python -m "$q.score" --ordinary > "$work/ordinary.json"
for name in receipts results rates ordinary
do
    cmp "$work/$name.json" "$a/$name.json"
done
python -m pytest -q "$a"
~~~

The [ordinary scores](ordinary.json) use the two [selected
examples](../natural_return/rows.json). By default the first uses
the complete L3-1503001 delivery at both stations. The second uses
the same [home 0 export](../confirm_view/hashes.json) for both
calculations. The full command below checks the actual deliveries
at A and B on L3-1513001.

For the additional [rate sensitivity check](RATES.md) evaluate
the same 1,024 observed signs at two fixed pairs. The resulting
log scores are approximately 26.523 and 3.235.

~~~sh
python -c '
from math import sqrt
from model.candidate_laws.unison_thread.turnaround import rates
c, m, y, _ = rates.collect(rates.prepare.ROOT)
points = [[sqrt(3)/2, h] for h in (1, 1.15)]
print(rates.Comparison(c, m, y).bounds(points, 0)[0])
'
~~~

## Regenerate the complete guided histories

Both runners extract `docs/arc/kernel/sphere.js` with Git at
Collider commit `1510d6f5e11f963990f80451bf813f30eab4ccac`.
They check SHA-256
`58d981a28455cb991acc2d999dd9b5616986d671506c8997127ec7b98f4688a2`.
The working branch of the Collider need not change.
[prepare](prepare.py) runs all 128 guided L1 starts through consent
with the specified initial loads and conditional ordering of offers.
It checks a second legal replay and the complete receivers at 0
and 79. The manifest binds the files for each history.

~~~sh
python -m "$q.prepare" ../large-defect-collider "$work/guided"
diff -qr "$work/guided" "$a/records"
python -m "$q.observe" "$work/guided" > "$work/receipts-replay.json"
cmp "$work/receipts-replay.json" "$a/receipts.json"
~~~

## Full ordinary comparison

The [ordinary runner](../run.py) selects the starts by output
directory name. The complete L3-1513001 run has 4,518 active
writes and a meter archive of about 279 MiB. The short scoring
window does not shorten the repair.

~~~sh
python -m "$p.run" ../large-defect-collider "$work/phase"
diff -qr "$work/phase" "$d/phase"
python -m "$p.run" ../large-defect-collider "$work/confirm"
cmp "$work/confirm/manifest.json" "$d/confirm_view/manifest.json"
~~~

If both complete histories are already available, use the included
phase records and set `confirm` to the full directory named
`confirm`. The first command below after the assignment reselects
the paths and verifies their station receipts. The second scores
the selected releases with both station deliveries.

~~~sh
confirm="$work/confirm"
python -m "$p.natural_return.read" "$confirm" > "$work/rows.json"
cmp "$work/rows.json" "$d/natural_return/rows.json"
python -m "$q.score" --ordinary "$confirm" > "$work/ordinary-full.json"
cmp "$work/ordinary-full.json" "$a/ordinary.json"
~~~

The [ordinary path reader](../natural_return/read.py) and
`--ordinary` always use the repository's complete phase archive
for L3-1503001. The comparison above checks that archive against
its independently regenerated copy. The two ordinary signs carry
no weight in the guided likelihoods.
