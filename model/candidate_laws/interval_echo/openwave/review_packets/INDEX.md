# Interval Echo local OpenWave reviews

| Study | Evidence and decision |
| --- | --- |
| Row 4 · Free particle stability | [Resubmission assessment](row_04/CHECKLIST.md), [single-load proposal](row_04/single_load/README.md) and [spectroscopy preparation](row_04/spectroscopy_release/README.md). |
| Row 8 · Antimatter and annihilation | [Decision and exact channel check](row_08/DECISION.md). |
| Row 9 · Light neutral decay product | [Common records and replay](../submission_preparation/row_09/README.md) and [local review dossier](row_09/DOSSIER.md). |
| Rows 19, 26, 27 and 28 · Gravity and dark matter | [Gravity packet](gravity/README.md), [dark-matter assessment](row_19/DECISION.md) and [four-row preparation index](../submission_preparation/GRAVITY.md). |
| Row 30 · Matter-wave dispersion | [Common records and replay](../submission_preparation/row_30/README.md) and [local review dossier](row_30/DOSSIER.md). |
| Independent preparation reviews | [Preparation index](preparation/README.md), [Row 4 proposed changes](preparation/acceptance_review/README.md) and [Rows 9 and 30 review](../submission_preparation/review_09_30_local/README.md). |

The Row 9 and Row 30 local dossiers share byte-identical files with the frozen `submission_preparation/` versions. This directory holds the differing files from the local review. Each version retains its own manifests and filing decision. Original relative paths in sealed files describe their reviewed layout.

From the RER root, the following commands reconstruct the original local layout in a temporary directory and replay each review's bounded checks. [Replay tool](../../../../../tools/replay_openwave_review.py)

```sh
python tools/replay_openwave_review.py interval_echo row_09/replay.py
python tools/replay_openwave_review.py interval_echo row_30/replay.py
```

[Filed Row 4 packages](../../../../../openwave/README.md)
