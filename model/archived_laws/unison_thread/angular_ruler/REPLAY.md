# Reproducing the directional and optical tests

Use the [Thread environment](../REPLAY.md) from the repository root.
No new settlements are needed. The [original openings](../compass/late_view/hashes.json)
and [comparison signs](../ranging/view/hashes.json) are the same
delivered reports used in the earlier tests. The two compact
extracts here are [the three-edge measurement](view/hashes.json)
and [the recorded offer pair](pairs/hashes.json).

~~~sh
set -e
p=model.candidate_laws.unison_thread.angular_ruler
d=model/candidate_laws/unison_thread/angular_ruler
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.read" | cmp - "$d/results.json"
python -m "$p.blind" | cmp - "$d/blind.json"
python -m "$p.optical" | cmp - "$d/optical.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Ruler.lean")
~~~

For full provenance use the existing [ordinary 157 archive](../compass/REPLAY.md)
with the manifest identified by [the hash list](view/hashes.json).
Use new directories for the extracts.

~~~sh
root=../runs/thread-compass-157
work=$(mktemp -d)
python -m "$p.collect" "$root" "$work/view"
python -m "$p.blind" "$root" "$work/pairs"
diff -qr "$work/view" "$d/view"
diff -qr "$work/pairs" "$d/pairs"
~~~

The collectors check every L3 file hash, the original repair audit
and both deliveries. The first collector obtains the residual using
both the incidence divergence and the orthogonally projected edge
data. The second reads the 0–3 offers from opposite endpoint slots.
Matching numerical libraries are needed for bytewise spectral
calculations. The [tests](test_ruler.py) also re-evaluate the
statistical polarization by independent integration, reconstruct
the directions by cross products, recompute every Pair answer
from one question at a time and check rotation and prefix invariance.

In [results](results.json) and [the follow-up](blind.json), read
the digits of *bits* in ascending origin label after omissions.
Each digit is four times a positive answer at $n$, plus twice
a positive answer at $a$, plus one for a positive answer at $b$.
The *normal* count uses direction $n$. The *linear_log* and
*blank_log* values use natural logs. Low and high means refer
to statistical radii on all the original [late labels](../compass/late.json).
In [the optical output](optical.json) the three bounds are
lower, upper and lower respectively, on mean squared signal
divided by three.
