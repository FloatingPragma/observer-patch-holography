# Reproduce the two-probe comparison

**1 · 2a · 2b.** Run at the repository root with the Thread
environment. For [the three panels](README.md) and the [ballot
control](STOCK.md), the compact views retain measured first
and second contacts, the meter readings used
here, both release homes' seals and the seals at 0 and 79.
Full [manifests](view/free/manifest.json) identify every archive
by its constituent file hashes. The other manifest links are
[selection](view/all/manifest.json), [reversal](view/reverse/manifest.json)
and [ballot](view/ballot/manifest.json).

~~~sh
set -e
d=model/candidate_laws/unison_thread/pair_motion
p=model.candidate_laws.unison_thread.pair_motion
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.forecast" | cmp - "$d/forecast.json"
python -m "$p.read" | cmp - "$d/results.json"
python -m "$p.read" reverse | cmp - "$d/reverse.json"
python -m "$p.stock" | cmp - "$d/stock.json"
python -m "$p.ballot" | cmp - "$d/ballot.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Balance.lean")
~~~

For all 1,472 complete repairs and 56,188 active writes, supply
a sibling Collider checkout with commit
`1510d6f5e11f963990f80451bf813f30eab4ccac` available and Node
installed. Each repair also runs under a second legal service
order. [The runner](settle.py) uses the versioned Thread trigger,
unchanged guided contacts and fresh consent checks. Only the
declared preparation and offer ordering change. The ballot run
uses the ballot recorded in the free view. Byte comparisons
apply in the original environment.

~~~sh
work=$(mktemp -d)
for x in free all reverse ballot
do
    python -m "$p.settle" "$x" ../large-defect-collider "$work/$x"
    python -m "$p.packet" "$x" "$work/$x" "$work/view/$x"
    diff -qr "$d/view/$x" "$work/view/$x"
done
python -m "$p.audit" "$work" | cmp - "$d/audit.json"
python -m "$p.ballot_audit" "$work" | cmp - "$d/ballot_audit.json"
~~~

[The first audit](audit.py) checks raw draw positions,
couplings, contact order and destinations, including all original
and reversed release masks. [The second](ballot_audit.py)
independently regenerates the two matched ballot panels.
[The loop extension](../shape/pair/README.md) uses the first
three panels.
