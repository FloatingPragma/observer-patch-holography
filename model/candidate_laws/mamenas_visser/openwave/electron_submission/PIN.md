# Candidate, source and observer instruments

The public M10 pin is Interval Echo `09f062f77f7f540f2783f128ae6314c5d8b818ea`. Its written-memory release retained a pair on the launch cell and received partial stability credit. The six other electron rows were untested on that candidate at the reviewed OpenWave revision. [Maintainer decision](https://github.com/openwave-labs/openwave/pull/754) · [Pinned criteria, individual cells and source hashes](UPSTREAM.json)

The locally nominated Mamenas–Visser candidate is `2ce7905b302b3aa413e95aabb8b6e3c838082e41`. Its zero-quadrupole six-level register, two triplets, oriented seam turns and service at the two endpoints come from the candidate credited to Piotr Mamenas and Maarten Visser. The public candidate implementation and the proposed release contain the same `candidate.py` Git blob, `431b490713c40f873d7d3041a211ae3030c5b2e7`. The earlier source also contains a stability pilot. A dated independent origin for every consequential endpoint assumption is a separate scientific question. [Public candidate source](https://github.com/FloatingPragma/observer-patch-holography/blob/2b09a4b32adf80fc0da71e1bde102c001009fdea/model/candidate_laws/mamenas_visser/candidate.py) · [Existing pin nomination](../release/PIN.md)

Each row states which material starts the experiment, how outcomes reach the next observer and what instrument constitutes a reading. Fresh delivery and retention of the actual comparison registers produce different physical experiments. Single-register comparisons, two-port calibrations, tagged daughter guides, energy sinks, boundary analyzers and orbitally circulating preparations each have their own hypotheses. The supplied tables, rotations, contrast estimates, energy standards, clocks, schedules and erasure controls belong to the named row. A physical identification across these preparations requires either a returned-source measurement or a finite implication on that source. [Candidate specification](../../SPEC.md) · [Material transport calibration](../stock_transport/README.md)

## Recover the scientific checkout

The portable Git bundle records the law-specific code, inputs and receipts used for the electron studies against public RER commit `6bf94c39e82f255cdcab6e01a8593a3ba70c69d3`. The research commit, tree, bundle SHA-256, Git reference and source inventory are in the [science record](SCIENCE.json). The bundle contains the research overlay on that public prerequisite. It gives the reader an immutable local source and preserves the published M10 ancestry. The package manifests and independent review bind the row dossiers separately. [Scientific source bundle](SCIENCE.bundle) · [Bound review inputs](PAYLOAD.json)

From a public RER clone containing the prerequisite, download the bundle and use an unused checkout path. The commands below assume the bundle was saved at `/path/to/SCIENCE.bundle`.

Place the [verifier](verify_science.py), `SCIENCE.json` and `SCIENCE.bundle` together in a review-kit directory. The first two files are included in each compact ZIP, under the same path as this document. The complete review set includes all three. From a clone containing the public prerequisite, using its scientific Python environment, run the following commands.

~~~sh
git bundle verify /path/to/review-kit/SCIENCE.bundle
git fetch /path/to/review-kit/SCIENCE.bundle refs/heads/mv-electron-evidence
git worktree add --detach ../mv-electron-replay FETCH_HEAD
.venv/bin/python -B /path/to/review-kit/verify_science.py ../mv-electron-replay
~~~

The compact per-row headline requires Python’s standard library and the files in its own download. The full scientific replays use Python, NumPy and SciPy, and the formal proofs use the repository’s Lean project. Sphere runs used as sources are represented by their deposited outputs and source checksums. Fresh generation of a large sphere is a distinct computation. The public simulation’s stability view illustrates Interval Echo. The local electron Atlas reads the Mamenas–Visser results and serves the seven review downloads. [Public stability view](https://floatingpragma.ai/oph/simulation/openwave/row-4/) · [Local Mamenas–Visser Atlas](http://127.0.0.1:8765/#particles/e)
