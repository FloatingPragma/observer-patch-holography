# Rebuild the four scientific studies

The [premise-test bundle](SCIENCE.bundle) contains the four studies, observations and finite proofs on top of the previously reviewed [gravity science bundle](../SCIENCE.bundle). The two compact DESI projections and the clock and polarization helpers used for this replay are included in the new scientific commit. The [commit, tree, SHA-256 and per-file digests](SOURCE.json) identify the exact revision. Both scientific commits exist locally. Neither has been pushed as part of this work.

Use a clone containing the public RER prerequisite `6bf94c39e82f255cdcab6e01a8593a3ba70c69d3`. Download the two identically named bundles into separate directories, such as `base/` and `tests/`. In a clone with that prerequisite, the commands below import both into the local object database and create a separate checkout.

```sh
git bundle verify /path/to/base/SCIENCE.bundle
git fetch /path/to/base/SCIENCE.bundle refs/heads/mv-gravity-science
git bundle verify /path/to/tests/SCIENCE.bundle
git fetch /path/to/tests/SCIENCE.bundle refs/heads/mv-gravity-premise-tests
git worktree add --detach ../mv-gravity-premise-replay FETCH_HEAD
```

From the new checkout use the RER Python environment and the Lean toolchain named in `Lean/lean-toolchain`. Row 19's full formation census and row 28's fresh contact projection read the mounted source archive, configurable via `MV_ARCHIVE`. The archived measurements and four short calculations can be checked offline. Each full run retains its own source preparation and instrument. The Python and Lean replays, compilers, numerical dependencies and USB readback are described in the [dark matter](../../gravity_geometry/row19_overlap/full_credit/README.md), [Newton](../../gravity_geometry/row26_stationarity/full_credit/README.md), [local metric](../../gravity_geometry/row27_metric/full_credit/README.md) and [cosmological constant](../../gravity_geometry/row28_level/full_credit/README.md) reports.
