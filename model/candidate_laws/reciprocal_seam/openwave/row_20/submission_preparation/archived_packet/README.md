# OpenWave row 20: electric force (Coulomb 1/r, electrostatics)

**Local grade Partial. Filing verdict HOLD.**

**What holds.** On the radius-24 camera of the Level 202 radius-7,904 settlement a born or booked charge leaves a stationary circulation in 34 of 37 births and 123 of 126 bookings. Two stations calibrate a meter from the enrolled geometry alone; it cancels every circulation, reads 0 after a closed route and ±2.635611 thirds of e after an open hop and its reverse. On six catalogue-selected preparations at three settlements the held outward voltage equals its charge-placement forecast, 3.084628 to 4.748547 thirds, at 0, 1, 3 and 8 counted field updates, and the immediate inverse restores the prebooking reading. Seeded draws of 4,096 loop-erased paths per specimen, from a path law the receipt also holds exactly, recover the forecasts within 0.2 thirds. On the 894-station source component of the rank-49 strict birth, every A + B/r in enrolled hops misses at least one of the held 9-, 13- and 17-hop means by more than 0.01578186 whole-charge potential units, and all nine held means at hops 9 to 17 exceed the forecast from hops 4 and 8.

**What fits.** Closed cuts read the charge they enclose on every finite owner graph, and the potential that two stations read is sourced by the −3-thirds unit of a native strict birth. On one twelve-port cell an analytically averaged reference gives an inverse-hop profile on its three shells.

**What is not yet shown.** An inverse-distance law on ranges that observers survey independently of the potential, any far-field reading, the field acting on a second charge, and the strength. No strength is claimed; a coupling derived from the mechanism is not yet shown.

**What would show it.** An observer's own range, fixed before any potential is read, on whose shells the closed cuts' flux crosses an area growing as range squared, with held shells that follow 1/R (experiment E20-B of the [appearance sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_20.md#the-experiment)); the phase of a carried charge in the field of another (E20-A); and a coupling that follows from the mechanism, never fitted.

The voltage gates are identities of the declared seam rule and meter. The meter, the unit seam weight, the hop ruler, the face chart, the heralds and the references are supplied or declared ([PREMISES.md](PREMISES.md)). The official M10 pin is Interval Echo, a different candidate ([PIN.md](PIN.md)).

## Files

| File | Content |
| --- | --- |
| [PR.md](PR.md) | Proposed upstream pull-request text, on HOLD |
| [DESIGN.md](DESIGN.md) | G0: clauses, observers, records, inputs, falsifiers, prior knowledge |
| [CLAUSES.md](CLAUSES.md) | G8: clause-by-clause assessment |
| [CONTROLS.md](CONTROLS.md) | G3: falsifiers, changed-law, planted and identity gates, statistics |
| [PREMISES.md](PREMISES.md) | Premise chain and choice ledger |
| [METHOD_NOTE.md](METHOD_NOTE.md) | G5: equations, code map, results, scope, not computed |
| [CELL.md](CELL.md) | G5: proposed cell text, 63 words |
| [PIN.md](PIN.md) | G7: candidate, revisions, release manifests, file hashes |
| [TASK_DRAFT.md](TASK_DRAFT.md), [PREREG_DRAFT.json](PREREG_DRAFT.json) | G1: unfiled drafts of a reproduction task |
| [data/](data/) | Byte-identical copies of the four row 20 receipts |
| [headline.py](headline.py) | G4: offline headline check, standard library only |
| [RECEIPT.json](RECEIPT.json) | G2: record of the headline run and the research reruns |
| [MANIFEST.sha256](MANIFEST.sha256) | G4: SHA-256 of every file of this folder |
| [CHECKLIST.md](CHECKLIST.md) | Section 10 checklist, completed for this package |

## Replay

From the repository root:

```sh
python3 -I -B openwave/20/headline.py
shasum -a 256 -c openwave/20/MANIFEST.sha256
```

The research replays, with the repository's Python environment:

```sh
row=model.candidate_laws.reciprocal_seam.openwave.row_20
for experiment in camera_electrostatics route_memory terminal_voltage camera_shells; do
  python -B -O -W error -m "$row.$experiment" --verify
done
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_20
```

Beginner page: [Atlas row 20](https://floatingpragma.ai/experiments/reciprocal-seam-row-20.html). Collider: [row 20](https://ldc.floatingpragma.ai/?experiment=row-20).
