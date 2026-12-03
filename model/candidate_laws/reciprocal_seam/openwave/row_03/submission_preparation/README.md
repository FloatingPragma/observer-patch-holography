# OpenWave 03 review packet

**HOLD for full credit.** The position-interference result is verified on the Level 202 tagged lower stock. The frequency observed on the isolated seam agrees with its measured exchange gap. The self-starting rest-frequency claim remains open. [Clause audit](../CLAUSE_AUDIT.md) · [Independent review](REVIEW.md) · [Draft claim](PR_DRAFT.md)

OpenWave’s benchmark asks for a self-starting, frequency-rigid internal oscillation at $\omega=mc^2/\hbar$. In this test the observer supplies elapsed time from their own calibrated clock. Phase and energy are separate readings. [Official criterion](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion) · [Atlas explanation](https://floatingpragma.ai/experiments/reciprocal-seam-row-3.html)

| Source | Revision and scope |
| --- | --- |
| Current OpenWave M10 pin | Interval Echo `09f062f77f7f540f2783f128ae6314c5d8b818ea`. [Canonical specification](https://github.com/openwave-labs/openwave/blob/main/openwave/xperiments/m10_oph/research/m10_theory_canonical.md#1-specification-of-record-and-the-pin) |
| Proposed Reciprocal Seam law | `161baf823dbdb809627b254cf5c2020964460dc2` adopts the native electric seam. [Re-pin draft](../../../../../../openwave/PR_Repin_Reciprocal_Seam/PR.md) |
| Archived material source | Reciprocal Seam v3 `97abf81d868bea3e3a4753302094804e4798afdd` supplies the recorded births and gateway bookings. [Versioned material replay](../../../RUNS.md) |
| Evidence examined | Row 3 controls through `5977e7334a32ab9e7a6d631d8eaff420c18046aa`. Independent replay and audit at `68fc59bc9b5dbd47bc993736432c0e8b7fb78897`. The LDC replay was checked at `65227738cf94125d9d795f996941efe260d80925` and the Atlas at `40114d42a4f9bbecc424f5bf429f03de8db246b2`. The running hand, continuous aperture and action-to-phase term have the experimental scope of their own source files. |

## Reproduce

The [SHA-256 manifest](SHA256SUMS) identifies the receipts, replay code and proof sources. From the RER root in the project Python environment, with the sibling LDC checkout and Node available:

```sh
OPENBLAS_NUM_THREADS=1 python -B \
  model/candidate_laws/reciprocal_seam/openwave/row_03/submission_preparation/replay.py
```

Add `--material /path/to/l202 --ports /path/to/ports.u8` to authenticate the underlying Level 202 records and native mouth table. Use `--cache` only if the signed catalogue is in a separate cache. Add `--lean` to check the named finite theorem sources as well as the numerical replays. [Public material archives](../../../../../../docs/research/LSS202_DATA.md) · [Filing requirements](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#11-the-packet)
