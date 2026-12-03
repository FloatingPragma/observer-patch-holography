# Reciprocal Seam research archive

[Reciprocal Seam](../reciprocal_seam/README.md) is the only active law under that name. This directory preserves earlier results for provenance. It is not a registered candidate and does not expose a version switch on the active simulator. Historical results retain their original preparation, detector and scope.

## Earlier material replays

- The early fourteen-cut run and its [specification](replay/V1_SPEC.md) and [terminal readouts](terminal_records/README.md) are here. Replay it from the RER root with `python -m model.candidate_laws.reciprocal_seam_history.replay`.
- Replay the deposited three-cut pilot with `python -m model.candidate_laws.reciprocal_seam_history.coupled_replay`. It calls the material kernel that the active law still uses. The [public source bundle](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/source.tar.gz), [table-source addendum](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/analysis/worker-source-addendum.zip) and [data register](../../../docs/research/LSS202_DATA.md#joined-law) preserve the deposited instrument and data identifiers.
- [Early photon, Higgs and current checks](experiments/PHOTON_AND_HIGGS.md) include the historical propagation and source controls. Later controls are in the [active observer experiments](../reciprocal_seam/observer_tests/).

## OpenWave

Use the [active OpenWave index](../reciprocal_seam/openwave/README.md) for current row findings and submission status. The archive keeps the [first comparison of prior partial rows](openwave/prior_rows.md), [Row 1’s original signed-contour survey](openwave/row_01/results.json), and [Row 4’s booked original-partner cohort](openwave/row_04/idle-pairs-202.json). The Row 4 archive contains its [original review checksum list](openwave/row_04/original-SHA256SUMS) and [checksums for the relocated subset](openwave/row_04/SHA256SUMS).
