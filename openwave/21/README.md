# OpenWave row 21: Lorentz covariance on Reciprocal Seam

**Local grade Partial. Filing verdict HOLD.** Expected mark ⚠️ at the stated scope. No mark is requested.

**What holds.** On a periodic planar screen built from the measured Level 202 face stencil, two free field trains set a clock and ruler whose transition converges to a Lorentz boost with a bounded finite error. Seven receiving lines read the held waveform: at period 512 the limiting boost predicts it within 0.0161 (bound 0.0312), the measured finite phase chart within 0.01338 (bound 0.03738), and a common time with the same ruler and the same moving-origin clock misses by 0.89894 (C1). On a separate supplied chart of observer 0's 19 recorded events, two frame descriptions keep all 81 causal comparisons and reverse the coordinate-time order of two spacelike first updates (C2). The 379-event union of four Level 202 observers has smooth 2+1 and 3+1 order embeddings; a spacelike antichain excludes an ultrastatic complete spatial line or circle (C3).

**What fits.** At ideal resolution a sharp circulation on the finite screen arrives before the long-wave cone (C1). In the neutral one-stock sector the chance of an arrival beyond half an owner hop per exchange exposure is bounded at every screen size (C6). A fully enrolled Level 6 reference gives an approximately round long-wave envelope (C4). The transported material clock on commissioned rank-43 copies reads its active exposure (C5). The rank-43 repair transfers an electric unit on both Level 202 cuts, and neither endpoint has a terminal hand at that contact (C7).

**What is not yet shown.** One limiting speed shared by every channel on a measured clock: no common proper speed is established, and on the registered enrollment the race results depend on the declared chart and calendar. Contraction of a freely moving material body. A native boost of a matter clock. Reciprocal field and matter dynamics. A third spatial direction on the optical construction. The field phases used as clocks were chosen with this row in view.

**What would show it.** A clock comparison that fixes the face steps per committed record; on that clock, the two-way time of every channel against range in every bearing; a freely moving body with a clock of its own that exchanges ticks with a rest family and yields endpoint records (experiment E21-B of the [appearance sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_21.md#the-experiment)); a field value that changes the record of a moving charge.

Each result names its construction and its observers in [DESIGN.md](DESIGN.md#results-by-construction). The results stand on different constructions and are not added up. Every time in them is a named observer's own record: the field calendar of the C1 apparatus, the journal version of C2 and C3 (no elapsed time), the declared hand of each C4 station, the chips of the C5 stations.

## Files

| File | Content |
| --- | --- |
| [PR.md](PR.md) | Proposed upstream pull-request text, on HOLD |
| [DESIGN.md](DESIGN.md) | G0: clauses, constructions, observers, supplied inputs, falsifiers, prior knowledge |
| [CLAUSES.md](CLAUSES.md) | G8: one row per clause of the official criterion |
| [CONTROLS.md](CONTROLS.md) | G3: falsifying records and executed controls |
| [PREMISES.md](PREMISES.md) | Choice ledger of section 3 |
| [METHOD_NOTE.md](METHOD_NOTE.md) | G5: equations, code map, results beside gates, scope |
| [CELL.md](CELL.md) | G5: proposed cell, 64 words |
| [PIN.md](PIN.md) | G7: candidate, revisions, release, file hashes |
| [TASK_DRAFT.md](TASK_DRAFT.md), [PREREG_DRAFT.json](PREREG_DRAFT.json) | G1: unfiled drafts of a reproduction task |
| [data/](data/phase-frame.json) | Byte-identical copies of eleven receipts |
| [headline.py](headline.py) | G4: offline replay of the headline numbers |
| [RECEIPT.json](RECEIPT.json) | G2: record of the replay run |
| [MANIFEST.sha256](MANIFEST.sha256) | G4: hashes of every file of this folder |
| [CHECKLIST.md](CHECKLIST.md) | Section 10 checklist with the row verdict |

## Replay

From the repository root:

```sh
python3 -I -B openwave/21/headline.py
shasum -a 256 -c openwave/21/MANIFEST.sha256
```

The first command uses the Python standard library only, imports nothing from the research code and reads only `data/`. The research replays behind the receipts are listed in [RECEIPT.json](RECEIPT.json).
