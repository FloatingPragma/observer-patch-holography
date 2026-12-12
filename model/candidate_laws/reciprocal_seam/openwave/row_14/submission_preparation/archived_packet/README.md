# OpenWave row 14: Baryons: mass ordering + charge profile

**Local grade Partial. Filing verdict HOLD.** The published simplest test is "m_n > m_p; positive core, negative shell". The package carries the charge-profile clause in part and requests no mark. The expected mark at the stated scope is ⚠️.

**What holds.** Registered home 48006002 and receiving owner 48006004 read the same signed charge profile of the neutral three-tag colour singlet that the row 13 records specify, before and after 58 booked full exchanges. About the load centres (the two tied centres weighted equally) and about the contact-energy centre, the expected inner charge is positive for every aperture weight x^r with 0 < x < 1, and the signed second moment is −1/3 e in squared port ranges.

**What fits.** The sign pattern, positive inside and negative outside, is the one the published test names, read in port ranges of one twelve-port cell.

**What is not yet shown.** The identification of the neutral candidate as a neutron and of the charged one as a proton; the rest-energy ordering of the two; a physical length scale for the port ranges; the formation of the preparation from a native release. The sign turns on two supplied pieces: the charge placement (14 of 28 placements on the same ports give each sign) and, for the load rule, the equal weighting of the tied centres. No record fixes either before the result.

**What would show it.** On one identified pair of candidates: one weighing observer reads both on one energy reference and its own clock, or the receivers of the three products of a decay of the neutral candidate into the charged one read the release on that reference; the same pair keeps its profile under a centre and tie rule written before the preparation is in view, with radii from an independent ruler ([solution sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_14.md)).

## Files

| File | Content |
| --- | --- |
| [PR.md](PR.md) | Proposed upstream pull-request text, on HOLD |
| [DESIGN.md](DESIGN.md) | Clauses, observers, records, supplied inputs, falsifiers, prior knowledge (G0) |
| [CLAUSES.md](CLAUSES.md) | One line per clause of the criterion (G8) |
| [CONTROLS.md](CONTROLS.md) | Falsifying records, executed controls, identities, readings beyond the window (G3) |
| [PREMISES.md](PREMISES.md) | Premise chain and choice ledger |
| [METHOD_NOTE.md](METHOD_NOTE.md) | Equations, code map, scope, what was not computed (G5) |
| [CELL.md](CELL.md) | Proposed cell text, 62 words (G5) |
| [PIN.md](PIN.md) | Candidate, revisions, release, official pin, file hashes (G7) |
| [TASK_DRAFT.md](TASK_DRAFT.md), [PREREG_DRAFT.json](PREREG_DRAFT.json) | Unfiled task draft and gates (G1) |
| [data/](data/) | Four byte-identical receipts |
| [headline.py](headline.py) | Offline headline check (G4) |
| [RECEIPT.json](RECEIPT.json) | Record of the headline run (G2) |
| [MANIFEST.sha256](MANIFEST.sha256) | SHA-256 of every package file (G4) |
| [CHECKLIST.md](CHECKLIST.md) | Section 10 checklist for this package |

## Replay

From the repository root, with Python 3.11 or later and its standard library:

```sh
python3 -I -B openwave/14/headline.py
shasum -a 256 -c openwave/14/MANIFEST.sha256
```

The research check of the full experiment needs the mounted release archive, and the proof needs Lean:

```sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.experiments.tagged_profiles.check "<observations>" --verify
cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/Profile.lean
```

Here `<observations>` is the observations folder of release `20261203-electric-seams-v1`. The research record is [the tagged profiles experiment](../../model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/README.md).
