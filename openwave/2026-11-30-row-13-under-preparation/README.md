# OW-13 · Baryons: bound state (p, n)

**Preparation for a separate prospective OpenWave task. Full-row result filing is on HOLD.** Observer comparisons establish a prepared three-colour correlation. Binding of the three identified quark constituents remains open.

Published criterion (static) — “a stable three-quark composite”. The standing M10.4 entry tests Interval Echo. This preparation evaluates Mamenas–Visser. RER’s current local grade is **Partial**. [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L115) · [Published M10 cell](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L448) · [Row register](../../model/candidate_laws/mamenas_visser/openwave/assessments.json)

## What the observers compared

The two laboratories can recover a prepared three-port determinant on the level-13 faces with fidelity at least 0.996831. Starting with independent colours, the retained comparator heralds a determinant above 0.99992, with acceptance about 4.45% and 0.352% on the respective words. The archived product launch has an upper bound of 0.003541. On sharp product service the finite product-branch theorem bounds determinant fidelity by 1/6 on any tested product face. [Experimental account](../../model/candidate_laws/mamenas_visser/openwave/row_16/README.md) · [Finite implication](../../model/experiments/mamenas_visser_family_measurements/nucleons/ProductBranch.lean)

The supplied determinant also survives at separated sites. Correlation and protected sector tags therefore do not discriminate binding on this apparatus. A comparison with separated fragments with matched services is part of the evidence.

## Level-202 observer records

The 10M face census found 75,042,456 one-mark and 75,026,603 two-mark faces. On the enrolled ordinary triples the two-station upper bound on determinant fidelity was 0.015814. The supplied determinant gave a lower bound of 0.936745. These reported bounds concern the tested faces and three-port preparation. [10M comparison and controls](../../model/candidate_laws/mamenas_visser/openwave/row_22/archive_colour_families/README.md) · [Run receipt](../../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/aws_1000_sweep_run.json) · [Simulation card and ranged access](../../docs/research/LSS202_DATA.md)

## Smallest remaining test

Tag three quark constituents independently and compare their compact composite against the same fragments serviced separately. Demonstrate a persistent joint response with a binding distinction that disappears on the separated control. A singlet that survives separation provides the correlation control.

## Reproduction and custody

Use the RER evidence checkout at `5a012463eaf8404116e509783dc16146beb2fc9f`. The original acquisition and this retrospective replay use the candidate, observers and input domains recorded in the experimental account. The SHA-256 list covers the cited specification, measurements and selected source files. The Git revision fixes their remaining repository dependencies. Run from the RER checkout root. If using a clean evidence checkout, copy this preparation directory into its openwave/ directory before checking the digest list. [Evidence custody](EVIDENCE.sha256) · [Replay result](STATUS.json)

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_16 --check
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.archive_colour_families.measure
LC_ALL=C LC_CTYPE=C LANG=C shasum -a 256 -c openwave/2026-11-30-row-13-under-preparation/EVIDENCE.sha256
```

row_16: reproduced results.json. The retained 10M colour-face replay gave 21 face panels, 42 station panels and determinant upper bound 0.015814 for ordinary preparations.

## Separate OpenWave preparation

The prepared author-side change registers one prospective task against the pinned upstream base. It leaves scoring to the maintainers after a qualifying result. Each proposed task number must be refreshed against the then-current roadmap before filing. [Draft cover](PR_DRAFT.md) · [Proposed diff](upstream.patch) · [Checklist](CHECKLIST.md)
