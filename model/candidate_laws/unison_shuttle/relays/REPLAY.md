# Reproduce the receiver tests

Use the [Shuttle environment](../REPLAY.md) from the repository
root. The five original archive locations are the same as in the
[all-destination replay](../journeys/README.md#replay).
The sixth has its own [manifest](held_l3/manifest.json) and
[seal receipts](held_l3/receipts.json). The raw settlements
stay outside Git. Recreate one only in a new directory. The
included tables support all scores without the raw files.

## Scores and finite implications

~~~sh
p=model.candidate_laws.unison_shuttle.relays
d=model/candidate_laws/unison_shuttle/relays
work=$(mktemp -d)
for part in score turn clocks odds local before weight
do
  python -m "$p.$part" > "$work/$part.json"
done
python -m pytest -q "$d"
(
  cd Lean || exit 1
  for proof in Influence Clock Odds
  do
    lake env lean "../$d/$proof.lean" || exit 1
  done
)
~~~

The tests check the outlet directions against charge records
and source contacts. They also reopen a complete small L1
settlement and check the selection and response tables there.
A test that changes a sign argument to the sensitivity
calculation checks that selection is independent of the sign.
Only measured columns of the actual delivery enter the scores.

## Reopen the five original settlements

~~~sh
set -- ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010 \
       ../runs/shuttle-L3-919006 ../runs/shuttle-L3-1020040 \
       ../runs/shuttle-L3-1130007
for part in read ring exit
do
  python -m "$p.$part" "$work" "$@" > "$work/$part.json" || exit 1
done
for part in audit audit_ring audit_exit
do
  python -m "$p.$part" "$work/$part" "$@" || exit 1
done
python -m "$p.verify" "$work" "$work/audit" "$work/audit_ring" "$work/audit_exit"
python -m "$p.initial" "$@"
~~~

[Receiver 0](read.py) and [receiver 1279](audit.py) reconstruct
the same 381,086 edge rows. The [loop reader](ring.py) and
[its audit](audit_ring.py) reconstruct 408,822 corner rows.
The typed column digests agree exactly across receivers.
The [outlet reader](exit.py) and [its audit](audit_exit.py)
agree on 15,730 opportunities and all decisions. The maximum
gradient discrepancy is below $6\times10^{-13}$. The
[opening check](initial.py) compares all 6,400 initial loads,
priorities, top margins and positive first choices.

The tables named for each start store the write `t`, source
`src`, edge `e` or corner `v`, signed sensitivity, winner sign
`s` and separation `d`. For the final label, zero padding of
the next reading is excluded by the write count in the
receipt. The `-exit` tables hold the pair `a,b` at home `i`
with signed load `q`, tied gains `f,J`, first rank `winner`,
first move `actual` and oriented contrasts. See the
[selection and calibration](STEERING.md) for the instrument
conventions.

## Execute or reopen the fresh settlement

~~~sh
h=../runs/shuttle-L3-1240030
# Only for a new directory
# python -m "$p.held" generate ../large-defect-collider "$h"
python -m "$p.held" "$h" "$work/held.npz" > "$work/held.json"
cmp "$h/manifest.json" "$d/held_l3/manifest.json"
cmp "$h/receipts.json" "$d/held_l3/receipts.json"
~~~

[The runner](held.py) checks the frozen files, original Collider
revision and kernel through [the full runner](../run.py).
Every transaction and every meter passes the second service
order and the [delivery checks](../records.py). Scoring uses
the shared reports available at 0's seal. The saved
[held report](held.json) pins the manifest and typed
outlet columns. Compare floating-point summaries with the
tolerances in the tests. Hashes describe the recorded build.
