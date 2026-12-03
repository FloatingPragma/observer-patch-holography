# Candidate and source

| Item | Source |
| --- | --- |
| Proposed candidate | [Reciprocal Seam at `97abf81d868bea3e3a4753302094804e4798afdd`](https://github.com/FloatingPragma/observer-patch-holography/tree/97abf81d868bea3e3a4753302094804e4798afdd/model/candidate_laws/reciprocal_seam) |
| Released sharp histories | [`20261201-versioned-v3` Level 202 archive, seed `2026120202`](https://github.com/FloatingPragma/observer-patch-holography/blob/97abf81d868bea3e3a4753302094804e4798afdd/model/candidate_laws/reciprocal_seam/v3/runs/level202-r3000/level202-central.json) |
| Existing OpenWave pin | [Interval Echo at `09f062f77f7f540f2783f128ae6314c5d8b818ea`](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/openwave/xperiments/m10_oph/research/m10_theory_canonical.md#1-specification-of-record-and-the-pin) |
| Separate candidate proposal | [Re-pin PR draft](https://github.com/FloatingPragma/observer-patch-holography/blob/ec90842d1fb055a67ed2dd6d9f2c051fed0a85f4/openwave/PR_Repin_Reciprocal_Seam/PR.md) |

The [archive receipt](data/core-meter.json) contains the five input digests and counts from the added terminal meter. The [release certificate](data/release-certificate.json) gives the exact comparator and changed-law probabilities. Both files are byte-identical to the versions on the proposed pin.

The exact calculation consumes the native [strict write and local guard](https://github.com/FloatingPragma/observer-patch-holography/blob/97abf81d868bea3e3a4753302094804e4798afdd/model/experiments/joined_seam/replay.py) and the [booked primary receipts](https://github.com/FloatingPragma/observer-patch-holography/blob/97abf81d868bea3e3a4753302094804e4798afdd/model/candidate_laws/reciprocal_seam/coupled/coupled_run.cpp). The row concerns only those operations during release. The formulation, limitations and map from code to observer effects are in the [method note](METHOD_NOTE.md).
