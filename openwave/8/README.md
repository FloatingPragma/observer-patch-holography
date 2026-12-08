# OpenWave row 8 · Antimatter + annihilation · Reciprocal Seam

**Local grade Partial. Filing verdict HOLD.** The package requests no mark. The evidence supports ⚠️ at the stated
scope. The official M10 column scores a different candidate (Interval Echo), where row 8 is 🚧.

**What holds.** The two owners of the rank-49 strict contact of the Level 202 shard, at offsets 1557806151 (double)
and 1557806150 (vacancy), read relative charges −e and +e against a declared two-single reference. One ordinary strict
service returns both readings and both loads to the reference with probability 1/2. Withheld service and each single
switch give 0. On a supplied curl-free field the clearing branch launches a field pulse, and owner 1557806886, which
shares neither endpoint, weighs it at 35/408 squared-field units from seven readings of its own seam. The nonclearing
branch is dark. The archive restores both charges on 161 of 302 strict contacts of the complete Level 1 to 4 spheres
and on 20 of 37 contacts of the Level 202 camera; 14 of those 20 cross a nominated distant receiver's threshold by
tick 64 on matched field replays.

**What fits.** The involution that complements both weak occupation bits and reverses endpoint order maps the source
pair and its reference onto themselves and exchanges the two single switches, and reversing both field signs commutes
with the free field step. The Gauss law of the seams and the field-energy balance of a hopping current are proved.

**What is not yet shown.** One energy ledger for matter and field on this event: opposite incoming circulations at
equal input field energy give 0 and 35/102 on the same healed matter, and the absolute field meter rises by 25/102 at
the clearing contact. A reference fixed without the restoration criterion. Identification of the excesses with a
physical particle and antiparticle. Photon counts and the two- and three-photon positronium channels.

**What would show it.** The ledger experiment of the
[solution sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_08.md#the-experiment): establish that
the seam field weights matter alternatives on the registered law, then solve one balance of material meter, collar
work and field energy over the incoming circulations and all four strict terms on this aperture, with a curl-free
source as the control that must balance. The positronium follow-on waits on a bound conjugate pair with spin and on
field modes with two helicities (rows 06, 07 and 29).

## Files

| File | Content |
| --- | --- |
| [PR.md](PR.md) | Proposed upstream pull-request text, on HOLD |
| [CELL.md](CELL.md) | Proposed cell text with the expected mark ⚠️ |
| [DESIGN.md](DESIGN.md) | G0: clauses, observers, records, supplied inputs, falsifiers, prior knowledge |
| [CLAUSES.md](CLAUSES.md) | G8: each clause of the criterion with its assessment and evidence |
| [CONTROLS.md](CONTROLS.md) | G3: falsifying records, executed controls, identities, statistics |
| [PREMISES.md](PREMISES.md) | Premise chain and the choice ledger of the forced-or-chosen test |
| [METHOD_NOTE.md](METHOD_NOTE.md) | G5: equations, code map, results beside gates, scope |
| [PIN.md](PIN.md) | G7: candidate, revisions, release, official pin, file hashes |
| [TASK_DRAFT.md](TASK_DRAFT.md) · [PREREG_DRAFT.json](PREREG_DRAFT.json) | G1 drafts, unfiled; all results already known |
| [headline.py](headline.py) | G4: offline recomputation of the headline numbers with negative controls |
| [RECEIPT.json](RECEIPT.json) | G2: record of the replay run |
| [CHECKLIST.md](CHECKLIST.md) | Section 10 checklist with the row verdict HOLD |
| [MANIFEST.sha256](MANIFEST.sha256) | SHA-256 of every package file |
| [data/](data/radiative-readout.json) | Byte-identical copies of the seven receipts the replay reads |

Research record: [row 8](../../model/candidate_laws/reciprocal_seam/openwave/row_08/README.md) ·
[solution sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_08.md) ·
[criterion and local grade](../../model/evaluation/openwave_criteria.json) ·
[Atlas page](https://floatingpragma.ai/experiments/reciprocal-seam-row-8.html)

## Replay

From the repository root:

```sh
python3 -I -B openwave/8/headline.py
shasum -a 256 -c openwave/8/MANIFEST.sha256
```

The first command uses the Python standard library only and runs in under one second. The research verifiers and
tests of the row, which need SymPy, NumPy and SciPy, run from the repository root with the repository's environment:

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_08.native_channel --verify
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_08.radiative_readout --verify
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_08
```
