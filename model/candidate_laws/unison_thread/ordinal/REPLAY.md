# Reproduce the five-target comparisons

Use the repository root and [Thread environment](../REPLAY.md).
The [short history](../phase/manifest.json) is present in full,
with manifest SHA-256
`714ea93a2db0c634e094a4f63755c858c98cccd6345f6371693028b787afee9f`.
The [second history](../confirm_view/manifest.json) has manifest
SHA-256
`b9349e5d8fc15499c1756bf5178bc742c0ba2f379c0563e6ea096e73d0474490`.
Both include the pinned Collider kernel and full legal replay
through consent and delivery.

Run the following from the repository root.

~~~sh
set -e
d=model/candidate_laws/unison_thread/ordinal
p=model.candidate_laws.unison_thread.ordinal
python -m "$p.read" | cmp - "$d/results.json"
python -m "$p.flat" | cmp - "$d/flat.json"
python -m "$p.projection" | cmp - "$d/projection.json"
python -m "$p.audit"
python -m "$p.transfer" | cmp - "$d/transfer.json"
python -m "$p.common" | cmp - "$d/common.json"
python -m pytest -q "$d"
~~~

The [primary traversal](read.py) on home 0's complete delivery
propagates the earliest target descendant backwards through
the actual slots. A forward sweep gives the latest ancestor
from each target. Find the earliest source close with target
ancestor at or after the hypothesized reply time. A separate
[check](audit.py) on home 1279's delivery follows each possible
source through exposed slot pairs by unions of ancestor sets.
A separate bit per source and target propagates access through
that target only after the required delay. These bits belong to
the reachability calculation. No bit is added to the simulator.
The check compares all five selected tables, entry for entry,
and the reported reversals. It uses at most 48 further active
writes on those selected launches and requires all 1,275 sources
fully resolved. The primary search used all active writes.

The [four-to-fifth comparison](transfer.py) in the first block
uses the saved [endpoint labels](times.npy). To recompute them
from the full second history use the following. The compact
confirmation view alone lacks the required appointments.

~~~sh
work=$(mktemp -d)
python -m model.candidate_laws.unison_thread.run ../large-defect-collider "$work/confirm"
cmp "$work/confirm/manifest.json" "$d/../confirm_view/manifest.json"
python -m "$p.transfer" --archive "$work/confirm" --dest "$work/check"
cmp "$d/times.json" "$work/check/times.json"
cmp "$d/times.npy" "$work/check/times.npy"
~~~

The export verifies both complete deliveries before extracting
the three windows. The two independent traversals must agree on
every label. The [receipt](times.json) binds the array, plan,
source manifest, seals, targets and construction. The array
axes are comparison, source in increasing home order after
excluding the five targets, and target. The sentinel for a
missing return is −1. All 19,125 entries are present.

[Summary](README.md) · [Geometry](PROOF.md) · [Flat cases](FLAT.md)
