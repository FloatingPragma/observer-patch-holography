# Recover the scientific source

Every local ZIP contains the four Git bundles, including the data projections needed for its offline calculations. A clone of the public RER repository containing `6bf94c39e82f255cdcab6e01a8593a3ba70c69d3` supplies the first prerequisite. The following imports create local source refs and a separate checkout. Set `bundle_dir` to the absolute path of the extracted ZIP's `source` directory. [Exact scientific commit, tree and file fingerprints](SOURCE.json)

~~~sh
git bundle verify "$bundle_dir/00-gravity.bundle"
git fetch "$bundle_dir/00-gravity.bundle" refs/heads/mv-gravity-science:refs/heads/mv-gravity-science
git bundle verify "$bundle_dir/01-premises.bundle"
git fetch "$bundle_dir/01-premises.bundle" refs/heads/mv-gravity-premise-tests:refs/heads/mv-gravity-premise-tests
git bundle verify "$bundle_dir/02-observers.bundle"
git fetch "$bundle_dir/02-observers.bundle" refs/heads/mv-gravity-observer-records:refs/heads/mv-gravity-observer-records
git bundle verify "$bundle_dir/03-physical.bundle"
git fetch "$bundle_dir/03-physical.bundle" refs/heads/mv-gravity-physical-observables:refs/heads/mv-gravity-physical-observables
git worktree add --detach ../mv-physical-observables refs/heads/mv-gravity-physical-observables
~~~

The studies are under `model/candidate_laws/mamenas_visser/openwave/gravity_geometry`. Their READMEs specify each complete acquisition and bounded standard-library replay. Use the RER scientific Python environment, and the version pinned by `Lean/lean-toolchain` for the formal modules. The galaxy supplement includes the original SPARC tabulations and the published lensing table, with a source reacquisition command. The distributed-screen acquisition reads the original formation USB at `MV_ARCHIVE`; refetching the astronomical chains needs the DESI public release. The offline replays need neither. [Galaxy shell test](../../gravity_geometry/row19_overlap/paid_shells/README.md) · [Tagged material and traceable calorimetry](../../gravity_geometry/row19_overlap/tagged_volume/README.md) · [Stationary bulk and physical boundary](../../gravity_geometry/row26_stationarity/physical_boundary/README.md) · [Two material routes](../../gravity_geometry/row27_metric/common_rulers/README.md) · [Distributed screen and sky](../../gravity_geometry/row28_level/distributed_records/README.md)

All three earlier scientific revisions remain identifiable by their original refs. The latest source manifest distinguishes files changed in the fourth increment from existing primary sources included for direct inspection in each download. The independent review and file manifests identify the exact local filing material.

