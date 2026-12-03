# OpenWave Row 4 · Particle stability

**Packet status · HOLD for filing.** The retrospective Level 202 result is verified on Reciprocal Seam at `97abf81d868bea3e3a4753302094804e4798afdd`. This packet documents the archived material detector. The current re-pin includes electric seams, so an outgoing Row 4 result must be audited on that source with its joint phase readout. [Filing checklist](CHECKLIST.md) · [Archived source and pin](PIN.md) · [Current re-pin draft](../PR_Repin_Reciprocal_Seam/PR.md)

## What the observers found

A native double–vacancy repair made a pair of adjacent weak singles. After four ordinary primary contacts, three aligned sign comparisons identified the original weak singlet at the same two addresses. The exact repair map gives singlet probability one on this window. A changed quiet operation preserves the sharp loads and reduces the probability to one quarter. [Method and proof](METHOD_NOTE.md) · [Atlas explanation](https://floatingpragma.ai/experiments/reciprocal-seam-row-4.html#singlet-certificate)

| Level 202 result | Readout |
| --- | ---: |
| Enclosed native births | 249 |
| Births with later contacts at both endpoints | 110 |
| Births with two later contacts per endpoint | 21 |
| Opposite signs in the simulated native terminal panel | 8,064 / 8,064 |
| Opposite signs after replacing the pair by independent marginals | 4,074 / 8,064 |
| Simultaneous 99% lower bound on singlet probability, per pair | 0.970414 |

## Packet

| File | Purpose |
| --- | --- |
| [PR draft](PR_DRAFT.md) | Short row-specific cover and proposed cell |
| [Method note](METHOD_NOTE.md) | Observer effects, finite implication and formal sources |
| [Task draft](TASK_DRAFT.md) | Terms for an independently registered confirmation |
| [Pin](PIN.md) | Candidate, separate re-pin and immutable evidence |
| [Checklist](CHECKLIST.md) | What the audit established and the open filing gates |
| [Data and hashes](SHA256SUMS) | Two pinned receipts and the exact packet files |

From this directory, run the offline check with Python 3.11 or later. It uses only the two included JSON receipts and the standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 -I -B headline.py
```

The [research audit](https://github.com/FloatingPragma/observer-patch-holography/blob/e1f3cfc564576d0b68e88a09113cbac6c77a2331/model/candidate_laws/reciprocal_seam/openwave/row_04/submission_preparation/AUDIT.md) records the full Level 202 data replay, both checked Lean files and the responses to each previous downgrade.
