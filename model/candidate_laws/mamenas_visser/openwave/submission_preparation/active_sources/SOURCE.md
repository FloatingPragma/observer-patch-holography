# Restore the local scientific source

Every row ZIP restores the same scientific revision, including the astronomical projections and local observer records. Obtain a checkout of the public RER project that contains commit `6bf94c39e82f255cdcab6e01a8593a3ba70c69d3`. Inside that checkout set `bundle_dir` to the absolute path of the extracted row's `source` directory. The following commands verify each prerequisite before importing its local ref. [Exact source commit, tree, bundle and file fingerprints](SOURCE.json) · [Public RER](https://github.com/FloatingPragma/observer-patch-holography)

~~~sh
git bundle verify "$bundle_dir/00-gravity.bundle"
git fetch "$bundle_dir/00-gravity.bundle" refs/heads/mv-gravity-science:refs/heads/mv-gravity-science
git bundle verify "$bundle_dir/01-premises.bundle"
git fetch "$bundle_dir/01-premises.bundle" refs/heads/mv-gravity-premise-tests:refs/heads/mv-gravity-premise-tests
git bundle verify "$bundle_dir/02-observers.bundle"
git fetch "$bundle_dir/02-observers.bundle" refs/heads/mv-gravity-observer-records:refs/heads/mv-gravity-observer-records
git bundle verify "$bundle_dir/03-physical.bundle"
git fetch "$bundle_dir/03-physical.bundle" refs/heads/mv-gravity-physical-observables:refs/heads/mv-gravity-physical-observables
git bundle verify "$bundle_dir/04-active.bundle"
git fetch "$bundle_dir/04-active.bundle" refs/heads/mv-gravity-active-sources:refs/heads/mv-gravity-active-sources
git worktree add --detach ../mv-active-sources refs/heads/mv-gravity-active-sources
~~~

The newest experiments are under `model/candidate_laws/mamenas_visser/openwave/gravity_geometry` in that checkout. Each study README specifies the original source intervention, instrument, held observations, independent controls, formal results and replay command. Scientific reacquisition uses NumPy/SciPy in the RER environment and its Lean toolchain. The formation-dependent acquisitions read `MV_ARCHIVE` and the astronomy acquisitions read the public survey releases. The five offline entry points per row use standard Python and the supplied records. Retain the row-specific header even when using the shared scientific source. [Recoil and work](../../gravity_geometry/row19_overlap/stress_balance/README.md) · [Proper ball](../../gravity_geometry/row26_stationarity/proper_ball/README.md) · [Source timing and directions](../../gravity_geometry/row27_metric/source_rays/README.md) · [Horizon clocks and astronomical comparisons](../../gravity_geometry/row28_level/survey_clocks/README.md) · [Angular construction at level 202](../../gravity_geometry/row28_level/level202_gateway/README.md)
