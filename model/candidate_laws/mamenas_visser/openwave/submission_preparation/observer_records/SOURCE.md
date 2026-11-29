# Reconstruct the scientific source

Every row download contains all three scientific bundles in its top-level `source` directory. The first requires the public RER commit `6bf94c39e82f255cdcab6e01a8593a3ba70c69d3`. The second adds the conserved-charge and radar studies. The third contains the experiments described in this package. Their ref names are distinct. From the RER repository the corresponding files are `submission_preparation/SCIENCE.bundle`, `submission_preparation/premise_tests/SCIENCE.bundle` and `submission_preparation/observer_records/SCIENCE.bundle` under the law's OpenWave folder. The [source manifest](SOURCE.json) gives the commits, tree and SHA-256 hashes.

In a clone containing the public prerequisite, set `bundle_dir` to the absolute path of the extracted `source` directory. These commands import each scientific revision and create a separate local checkout.

```sh
git bundle verify "$bundle_dir/00-gravity.bundle"
git fetch "$bundle_dir/00-gravity.bundle" refs/heads/mv-gravity-science
git bundle verify "$bundle_dir/01-premises.bundle"
git fetch "$bundle_dir/01-premises.bundle" refs/heads/mv-gravity-premise-tests
git bundle verify "$bundle_dir/02-observers.bundle"
git fetch "$bundle_dir/02-observers.bundle" refs/heads/mv-gravity-observer-records
git worktree add --detach ../mv-observer-records FETCH_HEAD
```

All scientific source paths are relative to that checkout. From the repository root the studies are under `model/candidate_laws/mamenas_visser/openwave/gravity_geometry` in `row19_overlap/source_work`, `row26_stationarity/regional_capacity`, `row27_metric/arrival_records` and `row28_level/receiver_capacity`. Each study README describes the reference preparations, Python version and dependencies, native source reacquisition, finite proofs and bounded offline replay. Use the toolchain specified in `Lean/lean-toolchain` and the RER Python environment for full reproduction. The archive's top-level `current.py` uses the Python standard library. Only USB reacquisition needs the external formation archive and only refetching the original DESI chains needs the survey server.
