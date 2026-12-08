# Row 22 checklist (section 10 of the submission guidelines)

**Local grade Partial. Filing verdict HOLD.** This is the checklist of [section 10](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#10-mandatory-submission-checklist), copied and completed by the preparer of this package on 8 December 2026 (Asia/Bangkok). The preparer's assessment is no independent audit (caution 7.12). G6, the audit of the exact outgoing version, and F4, the owner's authorization, are open.

## Identify the submission

| Field | Required entry | This package |
| --- | --- | --- |
| Requested decisions | Full credit (✅) on one row's complete official criterion, plus any accompanying pin change. | None while the row is on HOLD. The evidence supports at most a partial mark (⚠️) at the scope of the separation-work measurement. No pin change is requested here; the [repin draft](../PR_Repin_Reciprocal_Seam/PR.md) is separate and the owner's decision. |
| Rows and claims | The literal criterion, the dated upstream mark, the precise claim, the requested mark, the supplied inputs and the open clauses of each row. | Row 22, "Measure a linear confining potential between identified colour charges and recover a string tension near 1 GeV/fm." Upstream mark 🚧 on Interval Echo at OpenWave `a592cc61`. Claim: the separation work of a booked colour third read on Level 202 records, its infima and finite programs, and its colour-blind equality ([CLAUSES.md](CLAUSES.md)). Requested mark: none. Supplied inputs: [DESIGN.md](DESIGN.md). Open clauses: linear, confining beyond the tested reader, string tension. |
| Law and evidence | The pin, the proposed immutable pin if any, the reason for the correction, the packet paths and the manifest hashes. | Official pin Interval Echo `09f062f77f7f540f2783f128ae6314c5d8b818ea`. Candidate Reciprocal Seam, research records at `8c75dd3273f23d10492b805878f27eda9b87b2d2`; no immutable pin is proposed in this package. Packet `openwave/22/`, hashes in [MANIFEST.sha256](MANIFEST.sha256) and [PIN.md](PIN.md). |
| Public source of a row filing | The commit of this repository that carries the sources, the row's directory under `openwave/`, the manifest of the exact publication files, and the commands that reproduce the row from a clean copy of that commit. | No publication commit exists for this package. Directory `openwave/22/`. Manifest [MANIFEST.sha256](MANIFEST.sha256). Commands: `python3 -I -B openwave/22/headline.py` and `shasum -a 256 -c openwave/22/MANIFEST.sha256` from the repository root. |
| Simulator | The public URL, the mode or view, the implementation and the observable it demonstrates for each row. | `https://ldc.floatingpragma.ai/?experiment=row-22`; the page answers with HTTP 200. Its view, implementation and observable were not inspected for this package. Beginner page `https://floatingpragma.ai/experiments/reciprocal-seam-row-22.html`, read on 8 December 2026: it shows the 20 and 8 bookings and the contact contrast. |
| Outgoing version | Destination, base and head or exact diff hash, path and hash of the pull-request text, and attachment digests. | No outgoing version. The pull-request text is [PR.md](PR.md), hashed in [MANIFEST.sha256](MANIFEST.sha256). |
| Participants | Producer, Codex auditor, integrator and owner. | Producer: the preparer of this package. Auditor: not assigned. Integrator: not assigned. Owner: the author of the M10 column. |
| Review record | Date, time zone, audit path and the completed checklist. | 8 December 2026, Asia/Bangkok. No audit file yet. This checklist. |

## Assessment of every item

Each item keeps its requirement text from the guidelines. The line under it gives the status, the evidence path and the observed result.

### A. The claim meets the actual criterion

For a theorem-backed claim, trace each published clause to the conclusion it requires. Record which hypothesis the experiment discharges and what establishes the other hypotheses. Credit a complete chain and identify the first unsupported implication of an incomplete one.

- [ ] **A1. Terms read together.** The exact row clauses, the M10 admission terms and every applicable maintainer
  decision are cited with their versions. "Static" and another column's precedent do not waive the own-process
  rule.

  **OPEN.** The literal criterion and simplest test are cited with their upstream revisions (`4daf459`, `a592cc61`) in [DESIGN.md](DESIGN.md) and [PR.md](PR.md); the bar and the forced-or-chosen test are applied in [PREMISES.md](PREMISES.md). The open upstream threads at the head were not read for this package (section 2, step 1).

- [ ] **A2. Evidence per clause.** Each claimed clause has an evidence-linked assessment: full, weaker, absent or
  negative. The requested mark follows that assessment, and for approval every criterion clause warrants full
  credit. The record says which properties follow from the process and lists every supplied ingredient. A weaker or
  absent clause leaves the row on HOLD.

  **FAIL.** [CLAUSES.md](CLAUSES.md) gives an evidence-linked assessment of every clause: identified colour charges declared, potential Partial, linear open, confining fail on the tested electric reader and open beyond it, string tension open. The clauses do not warrant full credit. No mark is requested; the row is on HOLD.

- [ ] **A3. Law contribution established.** For each claimed property, the record states what the dynamics
  contributes and shows that the headline is not guaranteed by the alphabet, preparation, geometry, calibration or
  decoder. Native execution alone does not satisfy this item.

  **FAIL.** For the row's property, the colour dependence of separation work, the tested dynamics contributes nothing beyond the charge calibration: the electric reader sees only charge (`run_class`). The sub-half budgets come from the declared face step and the commissioned programs, and the half-unit floor from the integer current alphabet ([CONTROLS.md](CONTROLS.md), item c).

- [ ] **A4. Operational interpretation supported.** The chain from the process to observer records, observable and
  physical interpretation is explicit and checked. Hidden simulator state is confined to labelled audits. Calling a
  quantity charge, energy or spin is supported by the claimed tests. A reference signal is coupled to the actual
  source or its retained measured outcome; source-independent calibration alone is insufficient. Where a compiler
  consumes a derived source operator or coefficient, both its derivation and its faithful implementation are
  checked, and reading back the programmed value counts as no independent physical test.

  **OPEN.** The field instrument is explicit from records: seam readings, local payments, matched copies ([METHOD_NOTE.md](METHOD_NOTE.md)). The budget is no energy: no work calibration exists. The material-meter ground lines and block spectra are computed on the chamber operator; they are derivations, and only the route-register pointer probabilities are records ([COLOUR_CHANNEL.md](../../model/candidate_laws/reciprocal_seam/openwave/row_22/COLOUR_CHANNEL.md)).

- [ ] **A5. Existing work and limits retained.** Relevant established results, theorem hypotheses, prior failures
  and dependencies are read and cited. Neither positive nor negative conclusions exceed the tested domain. The search
  of this repository and of earlier studies for the same question is recorded with paths and commit, and every
  quotation was checked at its source.

  **PASS.** The solution sheet, the premise test of colour links, the row 12 colour string tests and the scorecard entries are cited with paths, and [PIN.md](PIN.md) binds their hashes at `8c75dd3`. The Interval Echo results of row 22 belong to a different candidate and enter nothing here. Quotations of the specification and the scorecard were checked at their files.

- [ ] **A6. Every outcome-deciding choice is forced or independent.** For each line of the section 3 ledger,
  check the control or proof. Where the row turns on the choice, cite the passage that fixed it. For a selection
  rule, trace its inputs, constraints and tie-breaks to their sources and check what they actually fix. Record
  `FAIL` for a deciding choice selected for the target. Record `OPEN` if dependence is unresolved or the origin
  of a deciding choice is unknown. Either finding puts the full-credit request on HOLD.

  **OPEN.** [PREMISES.md](PREMISES.md): the work calibration, the ruler, the ground-line difference beyond coupling 8 and the anchors are OPEN. The 197-booking program and the twenty pulse programs are selected for a lower budget and support existence statements only.

- [ ] **A7. The object and the property are named.** For a composite or prepared object, each part and each piece of
  the preparation was removed in turn, and the record says which the result needs. The claim names the smallest
  object and the exact property. No question whose answer decides the mark is left to the reviewers.

  **OPEN.** The object of the field claims is one booked colour third with neutral spectators; on the commissioned two-contact drive a neutral label gives 0 and the whole charge nine times the value ([field-control.json](../../model/candidate_laws/reciprocal_seam/openwave/row_22/field-control.json)). The chamber pieces (second stationary colour, lower weak compensation, selected sector) were not removed in turn.

### B. The headline can fail for the right reason

- [ ] **B1. Falsifying outcome specified for every claim.** The record answers **"What possible run outcome would
  falsify each claim?"** Before the claimed run, it records for each scientific claim the counterexample or outcome
  representable in the test domain, the measured quantity and detector, and the exact rejection condition or
  statistical threshold, with evidence that the detector can register the relevant effect. Proof counterexamples,
  statistical rejection and inconclusive timeouts are distinguished. A corrupted-input failure or a gate guaranteed
  to pass by construction does not fulfil this item for a claim of dynamical emergence.

  **OPEN.** Falsifying outcomes for every claim are in [DESIGN.md](DESIGN.md) and [CONTROLS.md](CONTROLS.md). They were written after the runs. The colour-relabelling gate is an identity of the charge-only reader and can only pass.

- [ ] **B2. Relevant alternative law tested.** The same observer and readout test an appropriate changed law on the
  claimed object. The result separates the target property from the competing law, with the relevant geometry and
  symmetry preserved. A changed magnitude alone does not establish a return-period claim.

  **OPEN.** No changed-law control on colour was run. The control that applies, a planted colour link routed through the readers, is not yet built ([CONTROLS.md](CONTROLS.md), item a).

- [ ] **B3. Detector and identities audited.** Planted effects are detected; integrity mutations and identities are
  listed separately. An impossible half charge, a planted phase or a corrupted file receives no emergence credit.
  Aliased readings are resolved without inserting the claimed answer.

  **PASS.** Planted effects: alternating path signs suppress every bare route-register success; reversed pulses raise all twenty budgets above 1/2. Integrity mutations of [headline.py](headline.py) and the identities are listed apart in [CONTROLS.md](CONTROLS.md).

- [ ] **B4. Coherence dependence stated.** Each claim says whether it uses classical branch statistics, coherent
  amplitudes or a conditional reconstruction, with the supporting calculation or control. Coherence is never
  credited because another component of the package uses it.

  **PASS.** Field budgets, payments and infima use sharp integer and rational words with no coherence. The route register assumes coherent bookings and no route diary on the bare arm; sharp electric records reduce its success to 1/20. The material meter is a spectral comparison ([METHOD_NOTE.md](METHOD_NOTE.md)).

- [ ] **B5. Records of a run.** A claim about what observers read is shown on the records of single runs, and a mean
  over runs is labelled as a mean. Where the two differ, as for integer currents against a mean field, the claim
  states which one it uses. A claimed force names the event that reads the records and the control that scrambles
  them.

  **OPEN.** The field readings are single sharp words on single copies, with no mean. The material-meter results are spectra of an operator, no records of single runs. No force is claimed.

- [ ] **B6. Controls change the claimed property.** Every filed control was run. Each changed-law control gives
  another answer on the property as claimed; a control that returns the same headline is reported as such and the
  claim is narrowed to the part that changes. The observable is reported beyond the claimed window, and each
  property that one reading combines is reported.

  **OPEN.** Every filed control was run. The colour-relabelling control returns the same answer, is reported as such, and the claim is narrowed to colour-blind separation work. No changed-law control exists. The budgets are reported at radii 4, 8, 12 and 24 and the material difference at separations 1 to 8.

### C. Calibration and the review objections are resolved at the claimed scope

- [ ] **C1. Inputs do not validate themselves.** All measured constants, fitted choices, scales and selection
  decisions are listed. Every calibrated claim identifies the independent test left after fitting and reports its
  outcome, misses included. Clocks, units and composition conventions agree. Conditional acceptance and the complete
  implementation error are propagated into the reported interval of the observable; floating-point residuals do not
  replace that interval.

  **PASS.** Supplied inputs are listed in [DESIGN.md](DESIGN.md). No value is fitted to a target. Units are squared thirds and material-meter units; no physical unit is claimed. Interval bounds are certified, and exact rationals carry no residual.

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

  **OPEN.** No maintainer review has decided row 22. The general questions of the M10.3 and M10.4 reviews are answered in [PREMISES.md](PREMISES.md) and [CLAUSES.md](CLAUSES.md): what fixed each piece, which property is claimed (colour-blind separation work), what the object needs. Ledger lines are OPEN.

- [ ] **C6. Space, if claimed.** Three directions and a distance rest on the candidate's position record and its
  far-field reading, with the limits of the rank-three theorem stated. A count of cells, a growth exponent, a
  spectral dimension or a declared three-dimensional routing earns no credit for dimension.

  **N/A.** No space or distance claim. The journal arrival count is stated as no ruler.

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

  **OPEN.** Law, preparation, face chart, booking order per tick and readers are specified in [DESIGN.md](DESIGN.md). The commissioned programs, the chamber and the route register run beside the registered services; whether they belong to the candidate is an open owner decision.

- [ ] **D2. No borrowed successes.** All claimed clauses run on the same candidate, with any common-source join
  implemented and tested. The source commit is retrievable and preserved, and a different tree of the main branch
  cannot replace it. Any pin proposal has the owner's recorded decision. A whole-object claim checks the joint state
  and observable, including correlations and one common physical transformation; matching marginals or separate
  relabelings are insufficient. Removed preparation assumptions do not reappear in the observer's references, inputs
  or controller. Random seeds, lookup tables, file names and run order leak no hidden input label into a reader
  described as blind or record-only.

  **OPEN.** All results are on Reciprocal Seam, on three constructions: the Level 202 camera, the Level 2 sphere and the three-cell chamber. They are reported apart (caution 7.21). The source revision is on main. The pin move has no owner decision.

- [ ] **D3. Timing is genuine.** Design, code, inputs, seeds, controls and numeric gates were frozen before the
  claimed confirmatory run, with pushed-history evidence and the applicable upstream task registration. Earlier
  pilots and discoveries are disclosed. Historical reproduction is labelled as such and never backdated into a
  prospective test; amendments preserve the original record.

  **OPEN.** All results are retrospective. No pushed G1 record or upstream task precedes them. [TASK_DRAFT.md](TASK_DRAFT.md) is unfiled.

- [ ] **D4. Execution matches the claim.** Receipts bind the frozen source and inputs. Literal native calls,
  enumeration, matrix powers and sampled histories are distinguished, and any compression has a checked equivalence
  argument.

  **PASS.** The receipts bind the camera and run manifest by SHA-256 ([PIN.md](PIN.md)). The research replay runs native stock bookings; the package replay is exact rational field arithmetic; the colour equality is a Lean proof plus enumeration of 1,764 cases; the intervals are certified bounds ([RECEIPT.json](RECEIPT.json)).

- [ ] **D5. Full outcomes retained.** Failures, timeouts, invalid and complement outcomes and failed alternatives stay
  available. Statistical claims state uncertainty, selection and power; finite samples establish no universal claim
  without the required proof. Composed instruments retain upstream as well as terminal failures. Numerical comparison
  centres and trace drift are distinguished from positive physical outcome laws, with gain and conditioning bounds
  where required.

  **PASS.** All 28 transfers are kept, including the eight with no lower budget and the boundary exception at 48011972 into 48011971. Reversed pulses and parked copies are kept. No statistical claim.

- [ ] **D6. A returning row resolves the recorded objection.** Cite the decision, the route taken and the
  evidence that meets the stated objection. For a choice that held the mark, show what fixes it independently
  or what removes the dependence. Give the A6 finding for each replacement. Where one setting can mask another,
  give the matched comparison across both. An unresolved replacement keeps the row on HOLD.

  **N/A.** Row 22 is no returning row: no maintainer decision exists on it.

### E. A reviewer can inspect and reproduce the submitted evidence

- [ ] **E1. Small offline check.** A reviewer can read the complete primary execution path and its bounded inputs.
  The headline reproduces in under 60 seconds, with command, environment, runtime and exit status recorded. A
  download-and-execute wrapper does not satisfy this item. Failed scientific gates produce a nonzero exit, verified
  by mutations of the actual checks. Verification preserves saved evidence, and an explicit first-record mode is
  distinguished from read-only replay.

  **PASS.** `python3 -I -B openwave/22/headline.py` exits 0 in 3.4 seconds with the standard library only ([RECEIPT.json](RECEIPT.json)). A changed data value in a scratch copy exits 1. Two in-memory mutations are rejected. The replay writes no file.

- [ ] **E2. Clean replay and custody.** A clean copy of the submitted commit reproduces the reported results, and
  manifest verification passes. Portability accommodations and provenance limitations are explicit and reviewed.

  **OPEN.** The replay and the manifest pass in this worktree. No publication commit exists, so no clean copy was replayed.

- [ ] **E3. Scientific adversarial review.** For each scientific claim, Codex attempts to refute the interpretation,
  reproduces or independently checks the headline, and tests a relevant competing law or counterexample. The record
  holds its verdict, the evidence and the producer components the audit used.

  **OPEN.** No independent audit of this package.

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

  **OPEN.** `tools/check_private_links.py` and `tools/check_docs_policy.py` exit 0 on this worktree; both scan tracked files and `docs/`, so they do not cover this untracked folder. `python -m model evaluate --check` and the openwave pytest were not run.

- [ ] **E6. The replay is the authors' own route.** The filed replay builds its operators from the pinned data and
  the equations of the method note and imports no reviewer script. The independence statement lists every imported
  module. Each step from the pinned law to the computed model has a small exact check or is named as outside the
  claim.

  **PASS.** [headline.py](headline.py) imports `collections`, `fractions`, `hashlib`, `json`, `pathlib` and `sys` only, builds the chart and operators from the copied receipts and the equations of [METHOD_NOTE.md](METHOD_NOTE.md), and imports no reviewer or research script. The stock-level replay is named as outside the package replay.

### F. Final submission and release

- [ ] **F1. Text matches the evidence.** Task, method note, receipt, proposed cell and pull-request description agree
  on candidate, result, supplied ingredients, limitations and requested mark. The cell meets the 65-word limit.
  Official decisions are attributed to the maintainers. The simulator URL was opened and the view, law and
  observable named for each row were verified. Any claimed continuum limit carries its derivation and hypotheses.
  Remaining criteria and anticipated acceptance are identified as research goals. Counts drawn from a computed law
  are labelled as draws, and the probability carries the claim. Every number word, dimension and name agrees with
  the specification, and the method note carries its `**Scope**:` line.

  **OPEN.** Task draft, method note, receipt, cell and pull-request text agree on candidate, results, supplied inputs and HOLD. The cell has 61 words. The method note has its scope line. The Collider view was not inspected.

- [ ] **F2. Outgoing diff and source reviewed.** The final OpenWave diff, pull-request text, paths, existing links
  and contribution requirements are checked against the intended base. The source files at the commit of this
  repository named in the pull request match the bound manifest, trace to the candidate, and pass the documented
  checks from a clean copy using only reviewer-accessible inputs and dependencies. The planned source link names
  that commit. Concurrent work is preserved.

  **OPEN.** No outgoing diff and no publication commit.

- [ ] **F3. Completed audit record signed.** The Codex auditor records the disposition of A1 through F2, with
  evidence for every applicable check and a reason for each `N/A`. All applicable checks through F2 pass. Producer and
  auditor identify the exact reviewed packet and outgoing diff, and the completed checklist is included or linked in
  the draft.

  **OPEN.** No auditor has signed.

- [ ] **F4. Owner authorization covers this version.** The owner's final authorization for the audited version and
  the actions it covers are recorded: pushing the source commit if it is unpublished, and opening the OpenWave pull
  request in the same release. The public commit is verified anonymously against the audited manifest before the
  pull request opens, and both immutable links are recorded after filing.

  **OPEN.** No owner authorization. Nothing is sent.

## Gates

| Gate | Disposition |
| --- | --- |
| G0 | [DESIGN.md](DESIGN.md) written; retrospective |
| G1 | OPEN: no registration precedes the results; [TASK_DRAFT.md](TASK_DRAFT.md) is unfiled |
| G2 | [RECEIPT.json](RECEIPT.json) records the package replay; the research replays need the mounted release |
| G3 | [CONTROLS.md](CONTROLS.md); no changed-law control on colour |
| G4 | [headline.py](headline.py) and [MANIFEST.sha256](MANIFEST.sha256) pass |
| G5 | [METHOD_NOTE.md](METHOD_NOTE.md) and [CELL.md](CELL.md) written |
| G6 | OPEN: no independent audit of an exact outgoing version |
| G7 | OPEN: the candidate differs from the official pin; the pin move is the owner's decision |
| G8 | [CLAUSES.md](CLAUSES.md): clauses open and one failing on the tested reader |
| G9 | OPEN: nothing is filed |

## Row verdict

**HOLD.** Reason: the evidence carries the separation work of a colour third on Level 202 records and shows that this electric work is the same for every colour. Colour-dependent confinement at calibrated separations is not established, no ruler or energy anchor exists, and no tension value is claimed. What would clear it: a reader that registers a planted colour link, then a colour-specific work at three or more separations on a calibrated ruler with one held out, converted with length and energy anchors fixed without this row; then an independent audit of the exact outgoing version (G6) and the owner's authorization (F4).
