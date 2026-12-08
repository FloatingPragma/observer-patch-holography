# Checklist of section 10: OpenWave row 30

**Row verdict: HOLD.** Local grade Partial. The evidence supports a partial mark (⚠️) at the stated scope and the package requests no mark. Reason: A3 and A6 fail for the gap of the Klein-Gordon limit, which the selected transverse phase sets; which direction is space is open; propagation rests on a specified continuous exposure, and ordinary settled repair gives zero free temporal advance. What would clear it: experiments E30-A and E30-B of the [solution sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_30.md#the-experiment) on one candidate, then G1, G6, G7 and F4. G6 (the audit of the exact outgoing version) and F4 (owner authorization) are OPEN.

Prepared on 8 December 2026 (Asia/Bangkok) by the producer of the package. No independent audit is recorded. The requirement text below is copied from [section 10 of the submission guidelines](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#10-mandatory-submission-checklist); each item carries its status, the observed result and its evidence.

## Identify the submission

| Field | Entry |
| --- | --- |
| Requested decisions | None while the row is on HOLD. No pin change is requested by this package. |
| Rows and claims | Row 30, "Recover the Klein–Gordon energy–momentum relation for propagating matter using independently identifiable spatial and temporal observables." Upstream mark 🚧 on Interval Echo at OpenWave `a592cc61` (acceptance review of 8 December 2026). Claim: the first sentence of [PR.md](PR.md). Requested mark: none; expected ⚠️. Supplied inputs: [DESIGN.md](DESIGN.md#supplied-inputs). Open clauses: [CLAUSES.md](CLAUSES.md). |
| Law and evidence | Official pin Interval Echo `09f062f7`; result on Reciprocal Seam, research revision `8c75dd3273f23d10492b805878f27eda9b87b2d2`; a pin move is the owner's decision and is open. Packet `openwave/30/`, [MANIFEST.sha256](MANIFEST.sha256). |
| Public source of a row filing | No public commit carries this package yet. Reproduction: `python3 -I -B openwave/30/headline.py` and `shasum -a 256 -c openwave/30/MANIFEST.sha256` from the repository root. |
| Simulator | [Collider row 30 view](https://ldc.floatingpragma.ai/?experiment=row-30): the corrected shard experiment of the research record, not the periodic array; not verified for this package. |
| Outgoing version | None. The PR text is `openwave/30/PR.md`, hashed in the manifest. |
| Participants | Producer: the preparer of this package. Auditor: pending. Integrator: pending. Owner: the repository owner. |
| Review record | 8 December 2026, Asia/Bangkok. Audit: pending. Checklist: this file. |

## Items

### A. The claim meets the actual criterion

For a theorem-backed claim, trace each published clause to the conclusion it requires. Record which hypothesis the experiment discharges and what establishes the other hypotheses. Credit a complete chain and identify the first unsupported implication of an incomplete one.

- [ ] **A1. Terms read together.** The exact row clauses, the M10 admission terms and every applicable maintainer
  decision are cited with their versions. "Static" and another column's precedent do not waive the own-process
  rule.

  **OPEN.** The row clause is cited at OpenWave `d4fc3e40` (simplest test) and the cell at `c9b5707a`; the M10.2, M10.3 and M10.4 decisions and the T11 precedent are cited through section 3 and 15 of the guidelines at `bab6818b`. The open M10 threads at the current upstream head were not read for this package. Evidence: [PR.md](PR.md), [DESIGN.md](DESIGN.md), [PREMISES.md](PREMISES.md).

- [ ] **A2. Evidence per clause.** Each claimed clause has an evidence-linked assessment: full, weaker, absent or
  negative. The requested mark follows that assessment, and for approval every criterion clause warrants full
  credit. The record says which properties follow from the process and lists every supplied ingredient. A weaker or
  absent clause leaves the row on HOLD.

  **OPEN.** Every clause has an evidence-linked assessment: the relation, the spatial and the temporal clauses are Partial, propagation is Partial with a fail on ordinary settled repair, emergence is open and declared for the gap. Every supplied ingredient is listed. Weaker clauses keep the row on HOLD. Evidence: [CLAUSES.md](CLAUSES.md).

- [ ] **A3. Law contribution established.** For each claimed property, the record states what the dynamics
  contributes and shows that the headline is not guaranteed by the alphabet, preparation, geometry, calibration or
  decoder. Native execution alone does not satisfy this item.

  **FAIL.** The gap of the Klein-Gordon limit is set by the transverse phase that the preparation selects; it vanishes at η = 0. The propagation needs the specified continuous exposure; the law's ordinary repair gives no travel and zero temporal advance. The relation's form follows from the bond terms on the declared periodic array. Evidence: [PREMISES.md](PREMISES.md), [CONTROLS.md](CONTROLS.md).

- [ ] **A4. Operational interpretation supported.** The chain from the process to observer records, observable and
  physical interpretation is explicit and checked. Hidden simulator state is confined to labelled audits. Calling a
  quantity charge, energy or spin is supported by the claimed tests. A reference signal is coupled to the actual
  source or its retained measured outcome; source-independent calibration alone is insufficient. Where a compiler
  consumes a derived source operator or coefficient, both its derivation and its faithful implementation are
  checked, and reading back the programmed value counts as no independent physical test.

  **OPEN.** Observers, records and observables are named, and spectra are labelled as derivation. Reading the transverse index as a direction of space or as an internal register is open, so the gap's interpretation is not supported by a record. Units are cell translations and exposures on a supplied calendar. Evidence: [DESIGN.md](DESIGN.md), [METHOD_NOTE.md](METHOD_NOTE.md).

- [ ] **A5. Existing work and limits retained.** Relevant established results, theorem hypotheses, prior failures
  and dependencies are read and cited. Neither positive nor negative conclusions exceed the tested domain. The search
  of this repository and of earlier studies for the same question is recorded with paths and commit, and every
  quotation was checked at its source.

  **PASS.** The package rests on the row record, the solution sheet, the choice ledger, the free-body premise test and the one-body-or-relay experiment, all hashed in PIN.md. The record keeps the prior negatives: the central journal read as a field fails the nearest-neighbour wave equation and a first-arrival detector reads no gap. Quotations were checked at their source in this worktree. Interval Echo results for row 30 belong to a different candidate and are not transferred. Evidence: [PIN.md](PIN.md), [solution sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_30.md).

- [ ] **A6. Every outcome-deciding choice is forced or independent.** For each line of the section 3 ledger,
  check the control or proof. Where the row turns on the choice, cite the passage that fixed it. For a selection
  rule, trace its inputs, constraints and tie-breaks to their sources and check what they actually fix. Record
  `FAIL` for a deciding choice selected for the target. Record `OPEN` if dependence is unresolved or the origin
  of a deciding choice is unknown. Either finding puts the full-credit request on HOLD.

  **FAIL.** Phase plates: FAIL for the gap as an output of the law. Which direction is transverse: OPEN. Periodic wiring and continuous exposure: OPEN (introduced with the row 30 work, outcome turns on them). Source owner and chart: OPEN (origin not on record). Coefficients 8 and 1: clear for row 30 on the dated record. Evidence: [PREMISES.md](PREMISES.md), [choice ledger](../../model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/README.md).

- [ ] **A7. The object and the property are named.** For a composite or prepared object, each part and each piece of
  the preparation was removed in turn, and the record says which the result needs. The claim names the smallest
  object and the exact property. No question whose answer decides the mark is left to the reviewers.

  **OPEN.** The object is one neutral load-one stock. Removing the continuous exposure (ordinary service) removes the travel; setting η = 0 removes the gap; the actual sphere wiring removes the two winding labels. The question that decides the gap reading, which direction is space, is open and is not handed to the reviewers; the row stays on HOLD. Evidence: [PREMISES.md](PREMISES.md), [CONTROLS.md](CONTROLS.md).

### B. The headline can fail for the right reason

- [ ] **B1. Falsifying outcome specified for every claim.** The record answers **"What possible run outcome would
  falsify each claim?"** Before the claimed run, it records for each scientific claim the counterexample or outcome
  representable in the test domain, the measured quantity and detector, and the exact rejection condition or
  statistical threshold, with evidence that the detector can register the relevant effect. Proof counterexamples,
  statistical rejection and inconclusive timeouts are distinguished. A corrupted-input failure or a gate guaranteed
  to pass by construction does not fulfil this item for a claim of dynamical emergence.

  **OPEN.** Falsifying outcomes, detectors and rejection conditions are stated, with the detector's sensitivity shown by the quarter-turn reference. They are written after the runs. Several gates are identities (CONTROLS.md, part c), and the winding test had no numeric threshold before it ran. Evidence: [DESIGN.md](DESIGN.md#falsifying-outcomes), [CONTROLS.md](CONTROLS.md).

- [ ] **B2. Relevant alternative law tested.** The same observer and readout test an appropriate changed law on the
  claimed object. The result separates the target property from the competing law, with the relevant geometry and
  symmetry preserved. A changed magnitude alone does not establish a return-period claim.

  **OPEN.** The law's ordinary primary service on the same stock and reader removes the travel (+0.00131 column), and ordinary settled repair gives zero advance at m = 0, 1, 2 on a prepared face. No changed law that keeps the array and changes the relation's form was run. The gapless two-dimensional reading returns the same frequencies. Evidence: [CONTROLS.md](CONTROLS.md#a-the-changed-law-control-on-the-rows-own-object).

- [ ] **B3. Detector and identities audited.** Planted effects are detected; integrity mutations and identities are
  listed separately. An impossible half charge, a planted phase or a corrupted file receives no emergence credit.
  Aliased readings are resolved without inserting the claimed answer.

  **OPEN.** Planted effects are detected: the quarter-turn phase, the charged fringe loss and its restoration, and five mutations in headline.py. Identities are listed separately. The clock alias 7π is excluded only by the supplied controller range 0 ≤ T ≤ 4π. Evidence: [CONTROLS.md](CONTROLS.md#b-planted-effects-the-instrument-detects), [headline.py](headline.py).

- [ ] **B4. Coherence dependence stated.** Each claim says whether it uses classical branch statistics, coherent
  amplitudes or a conditional reconstruction, with the supporting calculation or control. Coherence is never
  credited because another component of the package uses it.

  **PASS.** The frequencies use coherent amplitudes: O's interferometer reads the overlap of target and reference arms. The packet uses terminal load probabilities. The face uses an ideal coherent analyser under a phase-trivial lift of the field updates, as its record states. Evidence: [METHOD_NOTE.md](METHOD_NOTE.md).

- [ ] **B5. Records of a run.** A claim about what observers read is shown on the records of single runs, and a mean
  over runs is labelled as a mean. Where the two differ, as for integer currents against a mean field, the claim
  states which one it uses. A claimed force names the event that reads the records and the control that scrambles
  them.

  **PASS.** The receipts hold the complete column histograms of single copies; the packet reading is labelled as a mean over 2^25 draws, with the computed means beside it. Evidence: [data/cell-readings.json](data/cell-readings.json).

- [ ] **B6. Controls change the claimed property.** Every filed control was run. Each changed-law control gives
  another answer on the property as claimed; a control that returns the same headline is reported as such and the
  claim is narrowed to the part that changes. The observable is reported beyond the claimed window, and each
  property that one reading combines is reported.

  **OPEN.** Every filed control was run in the research record. The control that returns the same answer (the gapless two-dimensional reading) is reported, and the package claims no gap as an output of the law. The packet is read at one wait of 1,024 ticks only, and at η = 0 only. Evidence: [CONTROLS.md](CONTROLS.md).

### C. Calibration and the review objections are resolved at the claimed scope

- [ ] **C1. Inputs do not validate themselves.** All measured constants, fitted choices, scales and selection
  decisions are listed. Every calibrated claim identifies the independent test left after fitting and reports its
  outcome, misses included. Clocks, units and composition conventions agree. Conditional acceptance and the complete
  implementation error are propagated into the reported interval of the observable; floating-point residuals do not
  replace that interval.

  **PASS.** Constants, scales and selections are listed. The current calibration fixes s before the held frequencies are read; the independent test left after it is the agreement of the clock intervals with the forecasts, reported for all eight branches with no miss. Coarse-window failures enter the phase intervals. Units are stated as cell translations and exposures. Evidence: [CONTROLS.md](CONTROLS.md#d-intervals-selection-and-power), [CLAUSES.md](CLAUSES.md).

- [ ] **C2. Row 1, if claimed.** The evidence follows a route the review supports to law-selected units or a genuine
  configuration invariant. Supplied integrality and equivalent load-vector topology earn no quantization credit.
  Density and background limits are explicit, and known counterexamples are kept.

  **N/A.** No row 1 claim.

- [ ] **C3. Row 2, if claimed.** State selection is attributable to the dynamics beyond the preparer's choice, with
  holding or return demonstrated. The anchored energy passes either separated-copy additivity or an unanchored
  prediction compared with measurement. Lower modes and any separated-pair excess have evidence-linked dispositions.
  A transfer eigenray or an additive record cost alone is insufficient.

  **N/A.** No row 2 claim.

- [ ] **C4. Row 7, if claimed.** The evidence defeats the symmetry-preserving alternative. The supported route is
  either dynamical antipodal identification that retains directional information, or a full-turn sign and two-turn
  return measured by interference with finer turns. Even readers, vacuum erasure and planted phases are excluded as
  explanations of the claimed success.

  **N/A.** No row 7 claim.

- [ ] **C5. Review questions answered.** Every applicable prior criticism has a disposition and evidence. A
  follow-up to the M10.2 review answers its three questions: possible falsifiers, actual coherence dependence, and
  the separated-pair excess. A follow-up to the M10.3 or M10.4 review answers theirs: what fixed the piece the
  outcome turns on, which property the row claims, and what the object needs. Any remaining issue lies outside the
  requested claim and is explicitly scoped; a blocker is never relabelled as a caveat to obtain partial credit.

  **OPEN.** Row 30 has no maintainer review of its own. The published grounds that apply (a declared piece holds a row at 🚧, a supplied piece at ⚠️, and the T11 move of another column's Klein-Gordon cell to 🚧) are answered by the HOLD verdict and not resolved. Evidence: [PREMISES.md](PREMISES.md#the-strongest-case-below-full-credit).

- [ ] **C6. Space, if claimed.** Three directions and a distance rest on the candidate's position record and its
  far-field reading, with the limits of the rank-three theorem stated. A count of cells, a growth exponent, a
  spectral dimension or a declared three-dimensional routing earns no credit for dimension.

  **N/A.** No claim of three directions or of a distance. The two translation directions of the array are declared; which of them is space is recorded as open under A6.

- [ ] **C7. Row 4, if claimed.** The piece the persistence turns on passes A6, on the route the standing decision
  names. The claim states binding or persistence and the object it holds for. Each addressed operation of the
  preparation and the detector is checked as an operation of the law or is named as outside the claim. The record of
  every choice matches what the review found for the ✅ cell of another column: logged with its reason before the
  run, with no selection for persistence.

  **N/A.** No row 4 claim.

### D. One candidate and a traceable experiment

- [ ] **D1. Complete candidate bound.** Law, state, preparation, scheduler, controller, memory, read and reset
  operations, decoder and outcome alphabet are specified, and changed protocols are registered as new candidates
  with ancestry. The schedule is stated as a partial order of events or as local clocks, every schedule-dependent
  number of the claim was computed under it, and any dependence on a count of the events of the whole carrier is
  stated.

  **OPEN.** Law, preparation, exposure, readers and decoder are specified. The schedule is one time-independent exposure on fresh copies. The array is a specified preparation and no registered candidate; one definition of free evolution for the candidate is an open owner decision. Evidence: [PIN.md](PIN.md), [DESIGN.md](DESIGN.md).

- [ ] **D2. No borrowed successes.** All claimed clauses run on the same candidate, with any common-source join
  implemented and tested. The source commit is retrievable and preserved, and a different tree of the main branch
  cannot replace it. Any pin proposal has the owner's recorded decision. A whole-object claim checks the joint state
  and observable, including correlations and one common physical transformation; matching marginals or separate
  relabelings are insufficient. Removed preparation assumptions do not reappear in the observer's references, inputs
  or controller. Random seeds, lookup tables, file names and run order leak no hidden input label into a reader
  described as blind or record-only.

  **OPEN.** The array results stand on one construction. The settled-face result stands on another and is reported beside them without being joined. The research revision `8c75dd3` is on main. A pin decision is open. Evidence: [PIN.md](PIN.md).

- [ ] **D3. Timing is genuine.** Design, code, inputs, seeds, controls and numeric gates were frozen before the
  claimed confirmatory run, with pushed-history evidence and the applicable upstream task registration. Earlier
  pilots and discoveries are disclosed. Historical reproduction is labelled as such and never backdated into a
  prospective test; amendments preserve the original record.

  **OPEN.** All results are retrospective; nothing was frozen before the runs and nothing is backdated. Evidence: [DESIGN.md](DESIGN.md#what-was-known-before-the-runs).

- [ ] **D4. Execution matches the claim.** Receipts bind the frozen source and inputs. Literal native calls,
  enumeration, matrix powers and sampled histories are distinguished, and any compression has a checked equivalence
  argument.

  **PASS.** Exact rational spectral derivation, eigen-decompositions of the 24-port blocks, and seeded multinomial draws from the computed outcome laws are distinguished in the record and in the receipt. Evidence: [RECEIPT.json](RECEIPT.json), [METHOD_NOTE.md](METHOD_NOTE.md).

- [ ] **D5. Full outcomes retained.** Failures, timeouts, invalid and complement outcomes and failed alternatives stay
  available. Statistical claims state uncertainty, selection and power; finite samples establish no universal claim
  without the required proof. Composed instruments retain upstream as well as terminal failures. Numerical comparison
  centres and trace drift are distinguished from positive physical outcome laws, with gain and conditioning bounds
  where required.

  **PASS.** No bank is dropped; coarse-window failures are counted; uncertainty, selection and coverage are stated; the uniform bound is a proof on the declared mode family. Evidence: [CONTROLS.md](CONTROLS.md#d-intervals-selection-and-power).

- [ ] **D6. A returning row resolves the recorded objection.** Cite the decision, the route taken and the
  evidence that meets the stated objection. For a choice that held the mark, show what fixes it independently
  or what removes the dependence. Give the A6 finding for each replacement. Where one setting can mask another,
  give the matched comparison across both. An unresolved replacement keeps the row on HOLD.

  **N/A.** Row 30 has no maintainer decision on any candidate to resolve.

### E. A reviewer can inspect and reproduce the submitted evidence

- [ ] **E1. Small offline check.** A reviewer can read the complete primary execution path and its bounded inputs.
  The headline reproduces in under 60 seconds, with command, environment, runtime and exit status recorded. A
  download-and-execute wrapper does not satisfy this item. Failed scientific gates produce a nonzero exit, verified
  by mutations of the actual checks. Verification preserves saved evidence, and an explicit first-record mode is
  distinguished from read-only replay.

  **PASS.** `python3 -I -B openwave/30/headline.py` exits 0 in under a second with the standard library only. Five in-script mutations are rejected, and a changed value in a scratch copy of each receipt exits 1. The script only reads. Evidence: [headline.py](headline.py), [RECEIPT.json](RECEIPT.json).

- [ ] **E2. Clean replay and custody.** A clean copy of the submitted commit reproduces the reported results, and
  manifest verification passes. Portability accommodations and provenance limitations are explicit and reviewed.

  **OPEN.** The manifest verifies in this worktree. No submitted commit exists, so no clean-copy replay of it. Evidence: [MANIFEST.sha256](MANIFEST.sha256).

- [ ] **E3. Scientific adversarial review.** For each scientific claim, Codex attempts to refute the interpretation,
  reproduces or independently checks the headline, and tests a relevant competing law or counterexample. The record
  holds its verdict, the evidence and the producer components the audit used.

  **OPEN.** No independent adversarial review of this package version is recorded.

- [ ] **E4. Mandatory Codex audit.** Codex records a verdict on the exact outgoing version of every submission. The
  audit binds the applicable candidates and manifests, the claim wording, the attachments, the diff and the
  pull-request text. An award request also records the complete G6 audit and the applicable G0 to G8 confirmations.
  A second Codex worker within the project can perform the independent audit. Each blocking finding is resolved and
  its retest recorded.

  **OPEN.** No audit binds an outgoing version.

- [ ] **E5. Repository checks pass.** The packet files, manifests, the candidate's `EVALUATION.json`, its entry in
  [openwave_criteria.json](../../model/evaluation/openwave_criteria.json) and the review records agree. The packet's
  replay and tests pass, and these checks pass from the repository root, with their output attached:

  ```sh
  python -m model evaluate --check
  python tools/check_private_links.py
  python tools/check_docs_policy.py
  python -B -m pytest -q model/candidate_laws/<law>/openwave
  ```

  Submission-related violations are resolved; unrelated workspace diagnostics are identified separately. A clean
  checker replaces none of the scientific checks above. G9 waits for the actual upstream decision.

  **OPEN.** The repository-wide checks were not run for this package version.

- [ ] **E6. The replay is the authors' own route.** The filed replay builds its operators from the pinned data and
  the equations of the method note and imports no reviewer script. The independence statement lists every imported
  module. Each step from the pinned law to the computed model has a small exact check or is named as outside the
  claim.

  **OPEN.** headline.py imports argparse, fractions, math, json, pathlib and sys only, and builds every number from the copied receipts and the method note's equations. The reduction from the 24-port bonds to P and Q is checked by the research tests (`test_cell_spectrum.py`), not by an exact check inside the package. Evidence: [headline.py](headline.py), [METHOD_NOTE.md](METHOD_NOTE.md#terms-and-code).

### F. Final submission and release

- [ ] **F1. Text matches the evidence.** Task, method note, receipt, proposed cell and pull-request description agree
  on candidate, result, supplied ingredients, limitations and requested mark. The cell meets the 65-word limit.
  Official decisions are attributed to the maintainers. The simulator URL was opened and the view, law and
  observable named for each row were verified. Any claimed continuum limit carries its derivation and hypotheses.
  Remaining criteria and anticipated acceptance are identified as research goals. Counts drawn from a computed law
  are labelled as draws, and the probability carries the claim. Every number word, dimension and name agrees with
  the specification, and the method note carries its `**Scope**:` line.

  **OPEN.** Task draft, method note, receipt, cell and PR text agree on candidate, result, supplied pieces, limits and the HOLD verdict. The cell has 63 words. The method note has its scope line. The Collider and Atlas URLs respond but their views were not verified against this package. Evidence: [PR.md](PR.md), [CELL.md](CELL.md), [METHOD_NOTE.md](METHOD_NOTE.md).

- [ ] **F2. Outgoing diff and source reviewed.** The final OpenWave diff, pull-request text, paths, existing links
  and contribution requirements are checked against the intended base. The source files at the commit of this
  repository named in the pull request match the bound manifest, trace to the candidate, and pass the documented
  checks from a clean copy using only reviewer-accessible inputs and dependencies. The planned source link names
  that commit. Concurrent work is preserved.

  **OPEN.** No outgoing OpenWave diff, no public source commit.

- [ ] **F3. Completed audit record signed.** The Codex auditor records the disposition of A1 through F2, with
  evidence for every applicable check and a reason for each `N/A`. All applicable checks through F2 pass. Producer and
  auditor identify the exact reviewed packet and outgoing diff, and the completed checklist is included or linked in
  the draft.

  **OPEN.** No audit record.

- [ ] **F4. Owner authorization covers this version.** The owner's final authorization for the audited version and
  the actions it covers are recorded: pushing the source commit if it is unpublished, and opening the OpenWave pull
  request in the same release. The public commit is verified anonymously against the audited manifest before the
  pull request opens, and both immutable links are recorded after filing.

  **OPEN.** No owner authorization for this version.

## Filing gates

| Gate | Disposition |
| --- | --- |
| G0 | [DESIGN.md](DESIGN.md): clauses, observers, records, prior knowledge. No independent design review. |
| G1 | OPEN. Unfiled drafts only ([TASK_DRAFT.md](TASK_DRAFT.md), [PREREG_DRAFT.json](PREREG_DRAFT.json)). |
| G2 | [RECEIPT.json](RECEIPT.json) records the headline run and how the research result was computed. |
| G3 | [CONTROLS.md](CONTROLS.md). The changed-law control on the object removes the travel; no changed law that alters the relation's form was run. |
| G4 | [headline.py](headline.py) and [MANIFEST.sha256](MANIFEST.sha256) pass in this worktree. |
| G5 | [METHOD_NOTE.md](METHOD_NOTE.md) with its scope line; [CELL.md](CELL.md), 63 words. |
| G6 | OPEN. No independent audit of the exact outgoing version. |
| G7 | OPEN. The candidate is not the official pin; the pin move is the owner's decision. |
| G8 | OPEN. [CLAUSES.md](CLAUSES.md): no clause passes in the full sense. |
| G9 | OPEN. Nothing is filed. |
