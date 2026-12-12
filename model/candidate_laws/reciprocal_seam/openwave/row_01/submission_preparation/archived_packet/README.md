# OpenWave row 1 · Charge quantization on Reciprocal Seam

**Local grade Partial. Filing verdict HOLD.** No mark is requested. The evidence supports a partial mark (⚠️) at the stated scope. The official M10 pin is Interval Echo, on which row 1 is 🚧.

**What holds.** On two balanced Level 202 releases (release `20261203-electric-seams-v1`, ranks 49 and 5), observers on disjoint closed rims around the birth and around the distant stop read $(-1,0)$ or $(0,-1)$ in units of e, each with probability ½ and cross moment zero, after 0, 1 and 3 face updates. Every owner's comparison of its outward seam sum with its own charge reading stays balanced. The same readers read $(-1/2,-1/2)$, cross moment ¼, when half the exchange current is deposited on the same branch. Gauss fixes the seam gain: on every finite owner graph only gain one keeps every owner balanced.

**What fits.** The rim readings are deformation invariant, as an enclosed charge must be. The gauge group of the matter code makes every colour singlet whole given $Q=T_3+Y$, and the colour levels read ⅓ of the weak unit, which excludes $Q=Y$. With the declared table, completed services move charge between regions only in whole units. This account reproduces the whole-unit readings and is no pass of the literal topological clause.

**What is not yet shown.** The zero of charge per unit of load is supplied by the charge table: on the same history, pure hypercharge gives $(-1/2,-1/2)$ and a load offset gives $(1/2,-1/2)$ or its reverse. No record of the law fixes it. The field of the declared construction has real seam and face values and carries no winding class, so a native topological charge is not shown. The electric seam rule entered the law during the row's work, and the selection of the two births is not recorded.

**What would show it.** An absolute current across unequal loads, read against a reference fixed independently of the charge table, which fixes the zero per unit of load. A compact seam character coupled to the same records, or an equivalent native topological selector, computed where fractional alternatives are representable. A requirement dated before the row's work that fixes the electric seam rule, and a frozen rule that selects the births.

## Files

| File | Content |
| --- | --- |
| [PR.md](PR.md) | Proposed pull-request text, on HOLD |
| [CELL.md](CELL.md) | Proposed cell text, 65 words, expected mark ⚠️ |
| [DESIGN.md](DESIGN.md) | Clauses, named observers, records, supplied inputs, falsifiers, prior knowledge (G0) |
| [CLAUSES.md](CLAUSES.md) | Assessment of each clause of the official criterion (G8) |
| [CONTROLS.md](CONTROLS.md) | Falsifying records, changed-law controls, planted effects, identities (G3) |
| [PREMISES.md](PREMISES.md) | Premise chain and choice ledger with dates and verdicts |
| [METHOD_NOTE.md](METHOD_NOTE.md) | Equations, code map, results beside gates, scope line (G5) |
| [PIN.md](PIN.md) | Candidate, revisions, release and the hash of every file the package rests on (G7) |
| [TASK_DRAFT.md](TASK_DRAFT.md) and [PREREG_DRAFT.json](PREREG_DRAFT.json) | Unfiled confirmatory task; every result already known (G1) |
| [headline.py](headline.py) | Offline replay of the headline from [data/](data/) (G4) |
| [RECEIPT.json](RECEIPT.json) | Record of the replay run and of the research replays (G2) |
| [CHECKLIST.md](CHECKLIST.md) | Section 10 checklist, completed by the producer |
| [data/](data/) | Byte-identical copies of eight research receipts |
| [MANIFEST.sha256](MANIFEST.sha256) | SHA-256 of every file of this folder, paths from the repository root |
| [SHA256SUMS](SHA256SUMS) | The same hashes with paths relative to this folder, kept for the archive index |

## Replay

From the repository root:

```sh
python3 -I -B openwave/1/headline.py
shasum -a 256 -c openwave/1/MANIFEST.sha256
```

From this folder: `LC_ALL=C shasum -a 256 -c SHA256SUMS`.

The research replays of the receipt, with the model dependencies installed:

```sh
row=model.candidate_laws.reciprocal_seam.openwave.row_01
for study in spatial_degree enclosing_stations release_charge_operations; do
  python -B -O -W error -m "$row.$study" --verify
done
```

[Beginner explanation on the Atlas](https://floatingpragma.ai/experiments/reciprocal-seam-row-1.html) · [Large Defect Collider, row 1](https://ldc.floatingpragma.ai/?experiment=row-1) · [Research record](../../model/candidate_laws/reciprocal_seam/openwave/row_01/README.md) · [Appearance sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_01.md)
