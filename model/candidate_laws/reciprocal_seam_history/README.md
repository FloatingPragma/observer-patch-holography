# Reciprocal Seam research archive

[Reciprocal Seam](../reciprocal_seam/README.md) is the only active law under that name. This directory preserves earlier results for provenance. It is not a registered candidate and does not expose a version switch on the active simulator. Historical results retain their original preparation, detector and scope.

## Earlier material replays

- The early fourteen-cut run and its [specification](replay/V1_SPEC.md) and [terminal readouts](terminal_records/README.md) are here. Replay it from the RER root with `python -m model.candidate_laws.reciprocal_seam_history.replay`.
- Replay the deposited three-cut pilot with `python -m model.candidate_laws.reciprocal_seam_history.coupled_replay`. It reads the C++ producer, header, decoder and row schema from immutable Git objects and verifies all four SHA-256 digests. For a shallow repository, supply `--source-checkout /path/to/pinned-RER` or set `OPH_RECIPROCAL_HISTORY_CHECKOUT` for historical analysis commands. The archived revision is `161baf823dbdb809627b254cf5c2020964460dc2`. The active electric release uses the revised matter and link instrument. The historical release identifiers remain recorded in the [pinned December 1 data register](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/docs/research/LSS202_DATA.md). The private v2 material shards can be authenticated with the [whole-sphere identity](coupled_v2/level13-material-identity.json), and the original table is [stored in the repository](../reciprocal_seam/coupled/tables.bin.gz).
- [Early photon, Higgs and current checks](experiments/PHOTON_AND_HIGGS.md) include the historical propagation and source controls. Later controls are in the [active observer experiments](../reciprocal_seam/observer_tests/).

## Historical collider inputs

Several older analyses used commissioned collider preparations, detector records and instruments. Supply the original archive directory via the command’s explicit argument or set `OPH_HISTORICAL_LDC_CHECKOUT` to its checkout when the script requests it. The original dated instruments are identified by the [pinned historical collider revision](https://github.com/muellerberndt/large-defect-collider/tree/65227738cf94125d9d795f996941efe260d80925). Analyses that consume only the retained compact cell wiring can independently authenticate and replay it from RER. [Geometry fixture](../reciprocal_seam/openwave/row_12/submission_preparation/source/compact-cells.json.gz) · [Input verification](inputs.py)

## OpenWave

Use the [active OpenWave index](../reciprocal_seam/openwave/README.md) for current row findings and submission status. The archive keeps the [first comparison of prior partial rows](openwave/prior_rows.md), [Row 1’s original signed-contour survey](openwave/row_01/results.json), and [Row 4’s booked original-partner cohort](openwave/row_04/idle-pairs-202.json). The Row 4 archive contains its [original review checksum list](openwave/row_04/original-SHA256SUMS) and [checksums for the relocated subset](openwave/row_04/SHA256SUMS).

### Versioned journal publication tools

The pre-electric AWS worker and range-index publishers are preserved in RER commit `2125dadc65179574e66df1ecb4d4ee38e048b644`, under `model/candidate_laws/reciprocal_seam/cloud/`. For example, `git show 2125dadc65179574e66df1ecb4d4ee38e048b644:model/candidate_laws/reciprocal_seam/cloud/reader_index.py` recovers the historical local index builder. The active release builds its indexes from each registered native electric run and authenticates its publication through the current catalogue. [Electric campaign](../reciprocal_seam/cloud/electric_campaign.py) · [Release publisher](../reciprocal_seam/cloud/electric_publish.py)

## December 1 measurement inputs

Recipes in the registered pre-electric clock, thermal-history, causal-order, particle comparison and OpenWave studies name their original acquisition explicitly. Their historical identifiers are `20261201-coupled-v2` and `20261201-versioned-v3`. Older distribution URLs in frozen provenance identify the originally deposited objects. The current distribution serves the December 3 electric data. Archived bulk runs require the matching researcher-held inputs. [Active data and readout](../reciprocal_seam/RUNS.md)

The historical reader authenticates small complete-sphere runs and selected primary receipts against their December 1 SHA-256 values. It obtains these records from Git revision `161baf823dbdb809627b254cf5c2020964460dc2`; a shallow checkout can point `OPH_RECIPROCAL_HISTORY_CHECKOUT` at a checkout of that same revision. The current sphere manifest and terminal detector use the electric calibration. [Authenticated archive reader](source.py)
