# Row 12 · independent audit, 8 December 2026

**Local grade: Partial.** On a prepared balanced one-cell colour stock with commissioned coherent control and a retained field reference, native exchange columns and the unified pointer return a closed-loop electric character at one third of the lower weak frequency: at the calibrated whole-charge cycle the normalized colour return is exp(2πi/3), that is (−1/2, √3/2), with visibility 7/8 on an eight-term reference and 15/16 on sixteen terms. The third is the law's declared calibrated charge table, equivalent to the declared trace-free three-plus-two response H_p = P_p − Q_p with the weak calibration (0, −e). A localized string is not distinguished from ordinary electric dressing.

The audit covers this package and its research record [unified_character_check](../../model/candidate_laws/reciprocal_seam/openwave/row_12/unified_character_check/README.md). It applies the [register statuses](../../docs/registers/README.md#statuses) and the [submission guidelines](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md). Scripts, receipts, the Lean file and the compressed payloads are the audited bytes, listed in [evidence/MANIFEST.sha256](evidence/MANIFEST.sha256). [REVIEW.md](REVIEW.md) and the [source review](evidence/independent_review/REVIEW.md) are written by the session that produced the package; they are no independent review (caution 7.12). Filing is on HOLD.

## What holds

The auditor reran the package's checks.

| Check | Exit | Result |
| --- | --- | --- |
| `shasum -a 256 -c` on `SHA256SUMS`, `PAYLOAD.sha256` and `evidence/MANIFEST.sha256` | 0, 0, 0 | every listed file agrees |
| `headline.py`, package copy and research copy | 0 | colour charge 1/3, 252 balanced menus, 57 panels, 1,392 column applications, 342 branches, held colour return (−0.4375, 0.75777), visibility 7/8 |
| Acquisition `experiment.mjs` in a Large Defect Collider clone at core `f83aeb49` | 0 | counts as retained; inferred frequencies 1, 1, 1, 0, −3; ratios 1/3 |
| `source_ancestry` as a module, read-only | 0 | reproduces `source-ancestry.json` |
| `independent_review/row12_two_bank_review.py`, read-only | 0 | 2,048 words, 83,968 leaves |
| `mutation_checks.py`, with `TMPDIR` on a scratch folder | 0 | matches `mutation-checks.json` |
| Lean 4.29.1 on `ChargeCalibration.lean` and `StringEndpoint.lean` | 0, 0 | both compile |

An independent recomputation, with a script that imports nothing from the package, builds the icosahedral frames v_p and their Galois conjugates w_p (√5 → −√5). It finds:

- The five frame identities hold, and every port generator H_p = P_p − Q_p is trace-free on the five-level stock.
- Σ_p H_p = diag(4, 4, 4, −6, −6) and Σ_p w_{p,z} H_p = diag(0, 0, 0, −2, 2). The colour-invariant electric direction lies in their span, and the weak calibration (0, −e) gives Q = Σ_p a_p H_p = diag(1/3, 1/3, 1/3, 0, −1).
- One contact has determinant c⁴e^{−2iεθ}, the tangent trace is −2S, and exactly 252 = C(10,5) of the 1,024 sign words have strength-independent exposure.
- The overlap ((N − |s|)/N)e^{−isθ} holds for N = 8 and N = 16. Every quadrature of the [method note's table](METHOD_NOTE.md#the-observations) agrees. The dark probabilities are 23/32 and 1/2 − 7√3/32.
- The value turns on the declared trace balance and the number of colours. With the same frames and the same weak fit, a response P − 2Q gives 1/6, an n-plus-two code gives 1/n (1/2, 1/3, 1/4 for n = 2, 3, 4), and adding λI to each generator gives (−3λ − 1)/(3(2λ − 1)).

The derivation is a correct structural statement: one unit of weak charge is shared by three colours under a trace-free response. [ChargeCalibration.lean](evidence/ChargeCalibration.lean) proves linear arithmetic, a finite geometric sum and the visibilities 7/8 and 5/8. Its lemma `colour_charge_from_bank_clock` takes the link from the bank programme to the electric charge as the hypothesis `native_trace`.

## What fits

These items are consistent with the package's statements. They were not independently rebuilt, or they agree with the declared parts without testing them.

- **Native columns.** Equality of the native field shifts with the charge-table differences on all 153 primitive branches is asserted in [experiment.mjs](evidence/experiment.mjs), lines 244 to 248. The acquisition ran without error; the auditor did not rebuild the assertion.
- **Order of the sources.** Commits `4f0dc084`, `45e50136` and `161baf82` are dated 1, 2 and 3 December 2026. The specification at `4f0dc084` declares H_p = P_p − Q_p.
- **The two-bank programme.** The programme of 1 December 2026 realizes the declared trace balance on all 252 equal-exposure sign menus. Its [record](evidence/source_task/PROGRAM_TURN.md) states its purpose, "a heralded realization of the Standard Model global form", and its design reason: "The balanced programme words enforce determinant one by their two opposite rank-one phases." The record prescribes the five-and-five sign layout. The requirement of equal exposure at two unequal strengths with "no extra strength-dependent successful-branch timing correction" is the package's formulation in its [task manifest](evidence/source_task/manifest.json), written with the one-third result known (caution 7.35); the programme record does not contain it. With an all-positive idle word as the clock reference the sign sum is 10. The 252 of 1,024 follow from the requirement's own definition, and the 83,968 leaves enumerate that identity.
- **The loop readout.** It reads back the registered charge table through the registered flux-shift rule (caution 7.4). The [receipt](evidence/receipt.json) records `"sourceChargeTableInputToRuntime": true` and `"physicalObservation": false`. Given the registered columns the frequency cannot come out differently; the visibility depends on the reference. The 1,392 applications are three column lookups repeated over field words.
- **The controls.** Reverse, inverse, withheld, dephased, longer reference, refused and neutral are instrument and integrity checks. The whole-colour control changes the charge table. The mutation checks are custody mutations (caution 7.25).
- **The endpoint records.** `endpoints_connected` of [StringEndpoint.lean](../../model/candidate_laws/reciprocal_seam/openwave/row_12/StringEndpoint.lean) holds for every field that satisfies Gauss's law, so for ordinary dressing. The 108 endpoint witnesses are one preparation repeated across 36 panels and three circulation classes.

## Not yet shown

1. **The one third as an outcome of the law.** Three colour levels and the trace-free equal-rank response are declared in the [specification](../../model/candidate_laws/reciprocal_seam/SPEC.md#material-repair-and-booked-measurements), step 4, and its [electric table](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams). The value holds in every state and under every changed dynamic rule that keeps the three-plus-two code, the trace balance and the weak calibration: the verdict `declared` of [section 6](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#6-the-form-of-every-test). Under the [forced-or-chosen test](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#the-forced-or-chosen-test) both points hold: the response is a choice on which the value turns, and it answers to the Standard Model global form (cautions 7.34, 7.35 and 7.36). No control changes the dynamic rule while keeping the table; such a control returns one third (caution 7.39).
2. **"On a quark string".** The loop is the source's own path. The finding of [FULL_CREDIT_AUDIT.md](../../model/candidate_laws/reciprocal_seam/openwave/row_12/FULL_CREDIT_AUDIT.md) stands: a tube and ordinary dressing give the same enclosing turns.
3. **Link 9 of the [solution sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_12.md):** the absolute opening record on the release. The one-cell preparation is declared balanced.
4. **Link 10 of the solution sheet:** the cost of separating colour to long range.
5. **The charges −1/3 and +2/3** that the register statement names. The experiment shows a +1/3 colour stock.

None of the open links 9, 10 and 11 of the solution sheet is discharged.

## What would show it

| Open item | Smallest step |
| --- | --- |
| 1, the one third | A theorem on the registered law, from a requirement written independently of the Standard Model charge pattern, that excludes a representable alternative such as P − 2Q or P − Q + λI. |
| 2, the string | Experiment E12b of the solution sheet: a transverse cut at three separations, counting the seams that carry fractional flux, so that a tube and a spreading field give different readings. |
| 3, link 9 | The record named under "What decides link 9" in the solution sheet: a calibrated sharp charge reading of the held-reference half at one load-one home whose data half reads +1/3, together with the cut of its three facing owners. |
| 4, link 10 | The reader-level colour-link experiment E22 of [row 22](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_22.md). |
| 5, −1/3 and +2/3 | The same closed-loop reading on a −1/3 and a +2/3 preparation. |

## Replay

The package's own checks, from the repository root:

```sh
cd openwave/12
shasum -a 256 -c SHA256SUMS
shasum -a 256 -c PAYLOAD.sha256
(cd evidence && shasum -a 256 -c MANIFEST.sha256)
python3 -I -B evidence/headline.py
```

The source verifiers run on the research folder, from the repository root, with a Large Defect Collider checkout at core `f83aeb49` beside it:

```sh
row=model/candidate_laws/reciprocal_seam/openwave/row_12/unified_character_check
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_12.unified_character_check.source_ancestry
python3 -B "$row/independent_review/row12_two_bank_review.py"
python3 -B "$row/verify.py" . ../large-defect-collider
python3 -B "$row/mutation_checks.py" ../large-defect-collider
(cd Lean && lake env lean -DwarningAsError=true "../$row/ChargeCalibration.lean")
```

Platform notes:

- On macOS a regenerated `branches.json.gz` differs from the retained file in the gzip header byte (0x13 against 0x03) and in the deflate stream (184,645 against 183,985 bytes). The uncompressed content is identical, and the regenerated receipt differs only in `compressedSha256` and `compressedBytes`.
- On macOS `verify.py` in read-only mode exits 1: it compares a float residual exactly (4.3885e-17 there against the retained 4.5103e-17). With `--receipt-dir` on a scratch copy of `receipt.json`, `branches.json.gz` and `verification.json` and with `--write`, every scientific assertion passes.
- The evidence copies of `source_ancestry.py` and `mutation_checks.py` compute the repository root from the layout of the research folder. The package [README](README.md) describes the staging for a clean checkout.
