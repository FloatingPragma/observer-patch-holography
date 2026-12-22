# Replaying the two restored laws

[Interval Echo](archived_laws/interval_echo/README.md) and
[Mamenas–Visser](archived_laws/mamenas_visser/README.md) belong to the
[archive of earlier experiments](archived_laws/README.md#earlier-experiments-retained-for-reproduction).
Their files live under `model/archived_laws/`. The original Python imports and replay entry points are supported. Spindle is the
default replay, with Loom as its control. The general experiment command lists
the laws with adapters for that interface.

Install the [model requirements](../requirements.txt). From the root
of this checkout, run either replay.

```sh
python -c 'from model.candidate_laws.interval_echo import candidate; candidate.run([])'
python -c 'from model.candidate_laws.mamenas_visser import candidate; candidate.run([])'
```

The N₄ register in older receipts names Mamenas–Visser.
Its electron transport bundle uses Git LFS. The replays above do
not require a new experiment on a large sphere.

## Reproducing a historical comparison

The restore starts with the complete two package trees from
[archive-2026-12-17](https://github.com/FloatingPragma/observer-patch-holography/tree/archive-2026-12-17/model/candidate_laws).
Their top-level pages link to the historical snapshot where a
source has moved. The scores belong to the preparations and rubric
identified in each record.

The original experiments include frozen submission packets and
copies of older evaluation pages. They use the relative paths and
command names of that snapshot. Some comparisons with other laws
also depend on the old cosmology and Einstein-limit programs.
Use the original checkout when reproducing these comparisons or
checking the exact bytes of a historical package.

Current CI verifies both public replay entry points. The [historical
check inventory](../tools/historical_replay_checks.txt) identifies
unchanged tests and experiment proofs that use the original checkout.
New or edited tests and proofs run in current CI.

The [historical link inventory](../tools/historical_links.txt) records
relative references in the restored material whose destinations are
absent from this checkout. CI checks other links against the current
layout. Use the original checkout to follow historical references.

```sh
git worktree add --detach ../oph-december-17 archive-2026-12-17
```

This creates a separate directory. Follow the instructions and
dependency versions there. [Other archived comparisons](archived_laws/README.md)
link to their original code and records.
