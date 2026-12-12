# Fractional electric winding

**This folder is the package of OpenWave row 12 on the Reciprocal Seam law. Local grade: Partial. Expected mark: ⚠️. No full credit is requested. Filing: HOLD. No upstream award is claimed.** The [independent audit of 8 December 2026](AUDIT.md) records what holds, and its section [What would show it](AUDIT.md#what-would-show-it) states what full credit needs.

On a prepared balanced one-cell colour stock with commissioned coherent control and a retained field reference, native exchange columns and the unified pointer return a closed-loop electric character at one third of the lower weak frequency. All three colours give a normalized return phase of $2\pi/3$ at one whole-charge cycle, with visibility $7/8$ on an eight-term reference. The third is the law's declared calibrated charge table, equivalent to the declared trace-free three-plus-two response with the weak calibration $(0,-e)$. A matched-clock native contact task is consistent with the declared trace balance; the two weak reference readings then fix the colour value. A localized string is not distinguished from ordinary electric dressing.

- [AUDIT.md](AUDIT.md) is the independent audit: what holds, what fits, what is not yet shown and what would show it.
- [PR.md](PR.md) gives the held draft with its cell, argument, controls and filing boundary.
- [METHOD_NOTE.md](METHOD_NOTE.md) gives the complete informal derivation and observation protocol.
- [Illustrated explanation](explanation.html), [cell](CELL.md) and [complete checklist](CHECKLIST.md) provide the reader-facing comparison and the dispositions. The explanation is unpublished; the existing [public Atlas](https://floatingpragma.ai/experiments/reciprocal-seam-openwave.html) supplies context and no grade for this reading.
- [REVIEW.md](REVIEW.md) and the [source review](evidence/independent_review/REVIEW.md) are written by the session that produced the package; they are no independent review. The [Lean proof](evidence/ChargeCalibration.lean) and the [readiness record](evidence/READINESS.json) record the evidence and its scope.
- [PIN.md](PIN.md), [TASK_DRAFT.md](TASK_DRAFT.md) and [PREREG_DRAFT.json](PREREG_DRAFT.json) separate reproducibility from the pending prospective filing gate.

## Headline

From this directory:

```sh
sha256sum -c SHA256SUMS
python evidence/headline.py
```

On macOS use `shasum -a 256 -c SHA256SUMS`. The headline uses the Python standard library and reads without modifying data. It checks all evidence hashes, exact charge calibration, all 252 balanced sign menus, every retained unified outcome weight and density trace, the finite-reference characters and the correspondence to the independent and formal checks. Its reference execution takes less than one second. The full matrix, source and two-bank verifiers are supplied separately.

## Complete reproduction

Use OPH source baseline `b9a1a5f7feaaf03cb658448feadc738e427e72f1` and LDC core baseline `f83aeb4904beaea38672b5a3d8ba7ace2b48e734`. Set `ROW12_PACKAGE`, `ROW12_OPH` and `ROW12_LDC` to the absolute package, OPH checkout and LDC checkout paths. The LDC core pin has no row-specific experiment; install the supplied custody copies while retaining its pinned git HEAD. The source additions have their own hashes.

```sh
mkdir -p "$ROW12_LDC/science/row12_character"
cp "$ROW12_PACKAGE/evidence/experiment.mjs" "$ROW12_LDC/science/row12_character/experiment.mjs"
cp "$ROW12_PACKAGE/evidence/PROTOCOL.md" "$ROW12_LDC/science/row12_character/PROTOCOL.md"
ROW12_OUTPUT=$(mktemp -d)
cd "$ROW12_LDC"
node science/row12_character/experiment.mjs "$ROW12_OUTPUT"
cmp "$ROW12_PACKAGE/evidence/receipt.json" "$ROW12_OUTPUT/receipt.json"
cmp "$ROW12_PACKAGE/evidence/branches.json.gz" "$ROW12_OUTPUT/branches.json.gz"
```

On macOS the regenerated `branches.json.gz` differs from the retained file in the gzip header byte (0x13 against 0x03) and in the deflate stream (184,645 against 183,985 bytes). The uncompressed content is identical, and the regenerated receipt differs only in `compressedSha256` and `compressedBytes`.

The source scripts use the OPH module layout. In this repository the research directory `unified_character_check` holds the originals of the evidence files. On a clean baseline checkout, stage the evidence in that directory before running the Python source verifier:

```sh
ROW12_RESEARCH="$ROW12_OPH/model/candidate_laws/reciprocal_seam/openwave/row_12/unified_character_check"
mkdir -p "$ROW12_RESEARCH"
cp -R "$ROW12_PACKAGE/evidence/." "$ROW12_RESEARCH/"
cd "$ROW12_OPH"
python -m model.candidate_laws.reciprocal_seam.openwave.row_12.unified_character_check.source_ancestry
python "$ROW12_RESEARCH/verify.py" "$ROW12_OPH" "$ROW12_LDC"
python "$ROW12_RESEARCH/mutation_checks.py" "$ROW12_LDC"
python "$ROW12_RESEARCH/independent_review/row12_two_bank_review.py"
```

These verification commands are read-only by default. Their explicit `--write` option regenerates a retained receipt and is unnecessary for review. On macOS `verify.py` exits 1 in read-only mode: it compares a float residual exactly, $4.3885\times10^{-17}$ there against the retained $4.5103\times10^{-17}$. With `--receipt-dir` on a scratch copy of `receipt.json`, `branches.json.gz` and `verification.json` and with `--write`, every scientific assertion passes. NumPy, SciPy and SymPy versions are recorded in the independent result. Lean 4.29.1 with the OPH Mathlib dependencies checks the supplied proof with `-DwarningAsError=true`.

The package retains 342 complete unified branches and 83,968 independent bank leaf weights. The latter archive stores weights, while its verifier recomputes full matrix-effect completeness and positivity. The source is a prepared static native colour stock with commissioned coherent control and field-reference apparatus. The result carries no laboratory identification and no compact topological-invariant, spin, flavour or confinement claim.

`evidence/MANIFEST.sha256` binds the evidence files. `PAYLOAD.sha256` binds the package content without the audit, the review records and the checksum lists. `SHA256SUMS` binds every other file of this folder, including `AUDIT.md`, `REVIEW.md`, `REVIEW.json` and the payload manifest. Publication and upstream filing remain separate actions.
