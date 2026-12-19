# Repeating the circulation and clock tests

Use the [Thread environment](../REPLAY.md) at the repository root.
The original run used Python 3.12.6, NumPy 2.3.5, SciPy, Node and
the sibling Collider at `1510d6f5e11f963990f80451bf813f30eab4ccac`.
Keep Python assertions enabled. Keep each linked plan unchanged
as its bytes are part of the provenance.

## Read the compact receipts

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
d=model/candidate_laws/unison_thread/ring_scale
p=model.candidate_laws.unison_thread.ring_scale
work=$(mktemp -d)
compare_reader() {
  python -m "$p.$1" > "$work/$2.json"
  cmp "$work/$2.json" "$d/$2.json"
}
compare_reader read reading
compare_reader lifts lifts
compare_reader blind blind
compare_reader transfer transfer
compare_reader bound bound
python -m pytest -q "$d" "$d/../ordinary_fork" "$d/../route_audit" \
  "$d/../route_reciprocity" "$d/../route_hand"
(cd Lean && lake env lean "../$d/Clock.lean")
~~~

The [view](view/hashes.json) retains labels 52–57 of each arm,
including contact words, both opening columns, closing meter,
corner reports and signs. Other arms store their bytewise XOR with
the ordinary arm. [Pack](pack.py) reconstructs the arrays, including
the exact floating point bits. [Prior](prior.json) identifies the
ordinary opening and signed contact histories through 55.
[Masked](masked/sealed.json) and [fresh](fresh/receipts.json) give
the absolute outcomes for the route comparisons. Only the records
at the indicated origin labels enter the readers. Their availability
to the specified receiver is checked at its own seal.

The comparison of bytes targets the original environment. If the
floating point library changes, check the exact input hashes,
selections, signs and gains first, then the numerical differences
and the two independent decisions. See the [paired response](../route_audit/README.md),
[reciprocity](../route_reciprocity/README.md) and
[hand test](../route_hand/README.md) for their individual replays.

## Execute and verify complete settlements

Use a fresh directory for each run. The three L3 source directories
are `$old-large`, `$old-large-mirror` and `$old-fork`. To create them
from scratch use the L3 instructions in [the earlier replay](../one_write/REPLAY.md)
with those paths. The four-way mirror manifest is checked as a
whole even though only the individual launch and remote reversals
enter the new scale comparison. To regenerate the L2 files follow
[the ordinary fork replay](../ordinary_fork/README.md) with the
prefix `$fresh`. The workspace prefixes below select the existing
full runs.

~~~sh
old=../runs/thread-one-write-162
fresh=../runs/thread-ordinary-fork-165
repo=../large-defect-collider
python -m "$p.settle" "$repo" "$work/raw"
cmp "$work/raw/manifest.json" "$d/manifest.json"
python -m "$p.pack" "$old" "$work/raw" "$work/view"
diff -qr "$d/view" "$work/view"
python -m "$p.lifts" "$old-large" "$work/prior"
cmp "$d/prior.json" "$work/prior/prior.json"
cmp "$d/prior.npz" "$work/prior/prior.npz"
python -m "$p.blind" "$old-fork" "$work/masked"
diff -qr "$d/masked" "$work/masked"
python -m "$p.transfer" "$fresh" "$work/fresh"
diff -qr "$d/fresh" "$work/fresh"
~~~

Five L3 arms and three L2 arms are additional settlements. Repeating
each of the eight produced byte-identical archives in the original
environment. A repeat checks reproducibility. It adds no independent
initialization. For custody the packer also checks the stream positions
of shared errors. No recovered error draw is used as a detector mean.
The forecast calculations never replace a service step.
