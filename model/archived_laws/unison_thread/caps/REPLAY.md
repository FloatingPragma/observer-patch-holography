# Reproduce the cap experiments

**1 · 2a · 2b.** Run from the repository root in the Thread
environment with Node and the Collider checkout. The generator
reads the [pinned source](records/manifest.json) with `git show`
and checks the digest before any repairs. Use a new work
directory. The full comparison reruns 60 original settlements,
384 local trials, 1,024 remote trials and 1,600 two-pulse trials,
each under two legal service orders. Archives reconstructed in
another floating point environment can differ bytewise.

~~~sh
p=model.candidate_laws.unison_thread.caps
d=model/candidate_laws/unison_thread/caps
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.prepare" ../large-defect-collider "$work/base"
diff -qr "$d/records" "$work/base"
python -m "$p.read" "$work/base" | cmp - "$d/results.json"
python -m "$p.audit" "$work/base" | cmp - "$d/audit.json"
python -m "$p.phase" | cmp - "$d/phase.json"
python -m "$p.repeat" run ../large-defect-collider "$work/repeated"
cmp "$work/repeated/manifest.json" "$d/repeats.json"
python -m "$p.repeat" "$work/repeated" | cmp - "$d/counts.json"
python -m "$p.modes" | cmp - "$d/modes.json"
python -m "$p.remote" | cmp - "$d/remote.json"
python -m "$p.probe" run ../large-defect-collider "$work/probe"
cmp "$work/probe/manifest.json" "$d/probe.json"
python -m "$p.probe" "$work/probe"
python -m "$p.rate" | cmp - "$d/rate.json"
python -m "$p.mixed"
python -m "$p.grid" | cmp - "$d/grid.json"
python -m "$p.grid" run ../large-defect-collider "$work/grid"
cmp "$work/grid/manifest.json" "$d/trials.json"
python -m "$p.sweep" "$work/grid" | cmp - "$d/sweep.json"
python -m "$p.draws" "$work" | cmp - "$d/draws.json"
python -m pytest -q "$d"
~~~

The [original archive](records/manifest.json) contains complete
home files, pass measurements and version journals. Each compact
repeat manifest records every selected sign, digest of the entire
version file and the receivers' commitments. In the probe the
receiver list is 0, 0, 79 because the selected detector is itself
at 0. There are two distinct copies. During repair we compare the
entire non-hand history to its prescribed setting. The grid stores
the first actual pass file at each of the 50 settings for the raw
audit. Reusing it for verification requires every reconstructed
commitment to match exactly. The manifests allow recomputing
counts and bounds. A fresh run is needed to recheck the raw
versions outside the shared workspace.

The first remote reader wrongly expected every active answer
history to be distinct. That check stopped after the manifest
had been saved. The [corrected audit](DRAWS.md) checks streams,
full versions and agreements at seal. No trials changed. In
the original matched comparison we also corrected the search
for the first boundary crossing to check odd transfers on
**either** path. This moves the first crossing on 1581101 pm
versus mm to 13 from 18. The independently read [events](audit.json)
agree. Neither correction changes the release chosen at 11.

The [cap plan](PLAN.md), [local repeat plan](REPEAT_PLAN.md),
[first remote plan](REMOTE_PLAN.md) and [two-pulse plan](GRID_PLAN.md)
precede their respective trials. Only the conditional preparations
and hand streams change. The same repair law runs to consent.
Counts and uncertainties describe the specified experiments.
They do not estimate natural prevalence on random openings.
