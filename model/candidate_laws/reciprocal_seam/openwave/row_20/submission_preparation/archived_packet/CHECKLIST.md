# Submission checklist (section 10)

**Local grade Partial. Filing verdict HOLD.** Completed by the producer of this package on 8 December 2026 (Asia/Bangkok). A producer's statuses are no independent review; G6 and F4 are OPEN. Requirement texts are copied from [section 10 of the guidelines](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#10-mandatory-submission-checklist); only relative link paths are adjusted to this folder.

## Identify the submission

| Field | Entry |
| --- | --- |
| Requested decisions | None while the row is on HOLD. The evidence supports a partial mark (⚠️) at the stated scope. No pin change is requested by this package. |
| Rows and claims | Row 20, "Measure an inverse-distance far-field potential sourced by one elementary electric charge. A strength claim also needs α derived from the mechanism." Upstream mark 🚧 at OpenWave `a592cc61` (pinned candidate Interval Echo). Claim: a charge-sourced voltage read by two stations on six Level 202 specimens; the inverse-hop profile misses held shells. Requested mark: none. Supplied: meter, unit seam weight, hop ruler, face chart, heralds, references, charge table. Open: surveyed ranges, far field, field on a second charge, strength. |
| Law and evidence | Official pin Interval Echo `09f062f77f7f540f2783f128ae6314c5d8b818ea`; candidate Reciprocal Seam at research revision `8c75dd3273f23d10492b805878f27eda9b87b2d2`; no proposed immutable pin; packet `openwave/20/`; hashes in [PIN.md](PIN.md) and [MANIFEST.sha256](MANIFEST.sha256). |
| Public source of a row filing | None yet: no commit of this repository holds this folder. Commands: `python3 -I -B openwave/20/headline.py` and `shasum -a 256 -c openwave/20/MANIFEST.sha256` from the repository root. |
| Simulator | [Collider row 20](https://ldc.floatingpragma.ai/?experiment=row-20), HTTP 200 on 8 December 2026; view, implementation and observable not verified. |
| Outgoing version | None: no destination branch, diff or pull-request hash exists. |
| Participants | Producer: package preparation of 8 December 2026. Auditor: none yet. Integrator: none. Owner: not yet asked. |
| Review record | 8 December 2026, Asia/Bangkok; no audit path; this checklist. |

## Items

Each item gives the requirement text, then its status, evidence path and observed result.

### A. The claim meets the actual criterion

For a theorem-backed claim, trace each published clause to the conclusion it requires. Record which hypothesis the experiment discharges and what establishes the other hypotheses. Credit a complete chain and identify the first unsupported implication of an incomplete one.

- **A1. Terms read together.** The exact row clauses, the M10 admission terms and every applicable maintainer
  decision are cited with their versions. "Static" and another column's precedent do not waive the own-process
  rule.

  **Status: OPEN.** Evidence: [PIN.md](PIN.md), [CLAUSES.md](CLAUSES.md), [PR.md](PR.md). The criterion is cited from the local copy of MODELS.md at `d4fc3e40` (line 124), the M10 mark from the assessment at OpenWave `a592cc61`, the consumption rules and the M10.2 to M10.4 decisions as section 3 of the guidelines quotes them at `bab6818b`. The upstream text and the open M10 threads at the head of the day were not read for this package.

- **A2. Evidence per clause.** Each claimed clause has an evidence-linked assessment: full, weaker, absent or
  negative. The requested mark follows that assessment, and for approval every criterion clause warrants full
  credit. The record says which properties follow from the process and lists every supplied ingredient. A weaker or
  absent clause leaves the row on HOLD.

  **Status: OPEN.** Evidence: [CLAUSES.md](CLAUSES.md). Each clause has an evidence-linked assessment. The potential and the elementary charge are Partial; inverse distance is open (a miss on the hop ruler, untested on surveyed ranges); far field has no test; no strength is claimed. Supplied pieces are listed in [DESIGN.md](DESIGN.md). Absent clauses keep the row on HOLD.

- **A3. Law contribution established.** For each claimed property, the record states what the dynamics
  contributes and shows that the headline is not guaranteed by the alphabet, preparation, geometry, calibration or
  decoder. Native execution alone does not satisfy this item.

  **Status: OPEN.** Evidence: [DESIGN.md](DESIGN.md#what-the-law-contributes). The law contributes the preservation of DE − ρ under writes, swaps and face steps. Given it, the voltage is fixed by charge placement, enrolled geometry and the declared unit seam weight, and the shell profile is a property of the enrolled graph. The headline voltage agreement is guaranteed by the declared seam rule and meter.

- **A4. Operational interpretation supported.** The chain from the process to observer records, observable and
  physical interpretation is explicit and checked. Hidden simulator state is confined to labelled audits. Calling a
  quantity charge, energy or spin is supported by the claimed tests. A reference signal is coupled to the actual
  source or its retained measured outcome; source-independent calibration alone is insufficient. Where a compiler
  consumes a derived source operator or coefficient, both its derivation and its faithful implementation are
  checked, and reading back the programmed value counts as no independent physical test.

  **Status: OPEN.** Evidence: [METHOD_NOTE.md](METHOD_NOTE.md), [DESIGN.md](DESIGN.md). Observers, records and the declared meter are named; the meter weights are computed from the whole enrolled component, a declared instrument. Calling the reading a potential rests on that meter. A physical distance and a second charge's response are not yet shown.

- **A5. Existing work and limits retained.** Relevant established results, theorem hypotheses, prior failures
  and dependencies are read and cited. Neither positive nor negative conclusions exceed the tested domain. The search
  of this repository and of earlier studies for the same question is recorded with paths and commit, and every
  quotation was checked at its source.

  **Status: PASS.** Evidence: [PREMISES.md](PREMISES.md), [PIN.md](PIN.md). Row record, appearance sheet, row 01 ledger, seam-field premise test and the shell theorem are read and cited at `8c75dd32`; every quoted sentence was checked at its path. The miss on the hop ruler is retained and scoped to that ruler. Results of the appearance sheet that rest on a declared construction outside the scorecard note are not adopted.

- **A6. Every outcome-deciding choice is forced or independent.** For each line of the section 3 ledger,
  check the control or proof. Where the row turns on the choice, cite the passage that fixed it. For a selection
  rule, trace its inputs, constraints and tie-breaks to their sources and check what they actually fix. Record
  `FAIL` for a deciding choice selected for the target. Record `OPEN` if dependence is unresolved or the origin
  of a deciding choice is unknown. Either finding puts the full-credit request on HOLD.

  **Status: OPEN.** Evidence: [PREMISES.md](PREMISES.md#choice-ledger). The seam gain clears through the August 2026 requirement. Open: the electric seam field itself, the unit seam weight, the fit hops 4 and 8 and the source rule; the three held shells were added after the two-shell misses were known.

- **A7. The object and the property are named.** For a composite or prepared object, each part and each piece of
  the preparation was removed in turn, and the record says which the result needs. The claim names the smallest
  object and the exact property. No question whose answer decides the mark is left to the reviewers.

  **Status: OPEN.** Evidence: [DESIGN.md](DESIGN.md), [CONTROLS.md](CONTROLS.md#beyond-the-window). The object is one sharp −e source with balancing colour references. The references cannot be removed (a grounded voltage needs balanced charges); they were moved to hop 10 and to the radius-16 aperture, not removed. The property is the potential profile on enrolled-hop shells.

### B. The headline can fail for the right reason

- **B1. Falsifying outcome specified for every claim.** The record answers **"What possible run outcome would
  falsify each claim?"** Before the claimed run, it records for each scientific claim the counterexample or outcome
  representable in the test domain, the measured quantity and detector, and the exact rejection condition or
  statistical threshold, with evidence that the detector can register the relevant effect. Proof counterexamples,
  statistical rejection and inconclusive timeouts are distinguished. A corrupted-input failure or a gate guaranteed
  to pass by construction does not fulfil this item for a claim of dynamical emergence.

  **Status: OPEN.** Evidence: [DESIGN.md](DESIGN.md#falsifying-outcomes), [CONTROLS.md](CONTROLS.md). Falsifying outcomes are written, retrospectively. The voltage gates pass by construction once DE = ρ holds. The shell test has a representable falsifying outcome and the record holds it. No pre-run record exists.

- **B2. Relevant alternative law tested.** The same observer and readout test an appropriate changed law on the
  claimed object. The result separates the target property from the competing law, with the relevant geometry and
  symmetry preserved. A changed magnitude alone does not establish a return-period claim.

  **Status: OPEN.** Evidence: [CONTROLS.md](CONTROLS.md#a-changed-law-control-on-the-rows-own-object). Not run on the row 20 object. The gain sweep of the row 01 ledger and `cuts_agree_iff` address the seam gain on other objects.

- **B3. Detector and identities audited.** Planted effects are detected; integrity mutations and identities are
  listed separately. An impossible half charge, a planted phase or a corrupted file receives no emergence credit.
  Aliased readings are resolved without inserting the claimed answer.

  **Status: PASS.** Evidence: [CONTROLS.md](CONTROLS.md#b-planted-effect-the-instrument-detects). A planted exact A + B/r graph passes the forecast under both source signs and reads zero on the three-shell meter; the path sampler recovers a small circuit's tree law. Identities are listed apart under (c).

- **B4. Coherence dependence stated.** Each claim says whether it uses classical branch statistics, coherent
  amplitudes or a conditional reconstruction, with the supporting calculation or control. Coherence is never
  credited because another component of the package uses it.

  **Status: PASS.** Evidence: [PREMISES.md](PREMISES.md#returning-row-questions). All readings use sharp copies of each herald and exact classical seam values; no coherent amplitude enters.

- **B5. Records of a run.** A claim about what observers read is shown on the records of single runs, and a mean
  over runs is labelled as a mean. Where the two differ, as for integer currents against a mean field, the claim
  states which one it uses. A claimed force names the event that reads the records and the control that scrambles
  them.

  **Status: PASS.** Evidence: [METHOD_NOTE.md](METHOD_NOTE.md#equations). Specimen voltages are read on single sharp copies. The shell potential is a mean over 52 matched preparations and is labelled as a mean. No force is claimed; the event in which a second charge reads the field is not yet shown.

- **B6. Controls change the claimed property.** Every filed control was run. Each changed-law control gives
  another answer on the property as claimed; a control that returns the same headline is reported as such and the
  claim is narrowed to the part that changes. The observable is reported beyond the claimed window, and each
  property that one reading combines is reported.

  **Status: OPEN.** Evidence: [CONTROLS.md](CONTROLS.md). Every filed control was run, and the observable is reported beyond the window (hops 18 to 33). No changed-law control on the row's object exists.

### C. Calibration and the review objections are resolved at the claimed scope

- **C1. Inputs do not validate themselves.** All measured constants, fitted choices, scales and selection
  decisions are listed. Every calibrated claim identifies the independent test left after fitting and reports its
  outcome, misses included. Clocks, units and composition conventions agree. Conditional acceptance and the complete
  implementation error are propagated into the reported interval of the observable; floating-point residuals do not
  replace that interval.

  **Status: OPEN.** Evidence: [PREMISES.md](PREMISES.md#choice-ledger), [CONTROLS.md](CONTROLS.md). Supplied and declared inputs are listed. The held-out test after the two-shell fit is reported with its miss. No strength is calibrated or claimed; the charge unit rests on the declared branch Q = T₃ + Y. Values are exact rationals; the only interval is the path-bank coverage.

- **C2. Row 1, if claimed.** The evidence follows a route the review supports to law-selected units or a genuine
  configuration invariant. Supplied integrality and equivalent load-vector topology earn no quantization credit.
  Density and background limits are explicit, and known counterexamples are kept.

  **Status: N/A.** No row 1 claim.

- **C3. Row 2, if claimed.** State selection is attributable to the dynamics beyond the preparer's choice, with
  holding or return demonstrated. The anchored energy passes either separated-copy additivity or an unanchored
  prediction compared with measurement. Lower modes and any separated-pair excess have evidence-linked dispositions.
  A transfer eigenray or an additive record cost alone is insufficient.

  **Status: N/A.** No row 2 claim.

- **C4. Row 7, if claimed.** The evidence defeats the symmetry-preserving alternative. The supported route is
  either dynamical antipodal identification that retains directional information, or a full-turn sign and two-turn
  return measured by interference with finer turns. Even readers, vacuum erasure and planted phases are excluded as
  explanations of the claimed success.

  **Status: N/A.** No row 7 claim.

- **C5. Review questions answered.** Every applicable prior criticism has a disposition and evidence. A
  follow-up to the M10.2 review answers its three questions: possible falsifiers, actual coherence dependence, and
  the separated-pair excess. A follow-up to the M10.3 or M10.4 review answers theirs: what fixed the piece the
  outcome turns on, which property the row claims, and what the object needs. Any remaining issue lies outside the
  requested claim and is explicitly scoped; a blocker is never relabelled as a caveat to obtain partial credit.

  **Status: PASS.** Evidence: [PREMISES.md](PREMISES.md#returning-row-questions). Row 20 carries no maintainer decision. The three M10.2 questions are answered at this scope.

- **C6. Space, if claimed.** Three directions and a distance rest on the candidate's position record and its
  far-field reading, with the limits of the rank-three theorem stated. A count of cells, a growth exponent, a
  spectral dimension or a declared three-dimensional routing earns no credit for dimension.

  **Status: OPEN.** Evidence: [CLAUSES.md](CLAUSES.md). The inverse-distance clause needs a distance. The record holds enrolled hops, a declared ruler; no position record or far-field reading supports a physical distance.

- **C7. Row 4, if claimed.** The piece the persistence turns on passes A6, on the route the standing decision
  names. The claim states binding or persistence and the object it holds for. Each addressed operation of the
  preparation and the detector is checked as an operation of the law or is named as outside the claim. The record of
  every choice matches what the review found for the ✅ cell of another column: logged with its reason before the
  run, with no selection for persistence.

  **Status: N/A.** No row 4 claim.

### D. One candidate and a traceable experiment

- **D1. Complete candidate bound.** Law, state, preparation, scheduler, controller, memory, read and reset
  operations, decoder and outcome alphabet are specified, and changed protocols are registered as new candidates
  with ancestry. The schedule is stated as a partial order of events or as local clocks, every schedule-dependent
  number of the claim was computed under it, and any dependence on a count of the events of the whole carrier is
  stated.

  **Status: PASS.** Evidence: [DESIGN.md](DESIGN.md), [METHOD_NOTE.md](METHOD_NOTE.md#terms-and-code). Law, preparations, interventions, meter and outcomes are specified. The face step acts on the whole component once per counted update, a whole-carrier step; the voltage is invariant under it, and single-seam readings and circulations depend on it.

- **D2. No borrowed successes.** All claimed clauses run on the same candidate, with any common-source join
  implemented and tested. The source commit is retrievable and preserved, and a different tree of the main branch
  cannot replace it. Any pin proposal has the owner's recorded decision. A whole-object claim checks the joint state
  and observable, including correlations and one common physical transformation; matching marginals or separate
  relabelings are insufficient. Removed preparation assumptions do not reappear in the observer's references, inputs
  or controller. Random seeds, lookup tables, file names and run order leak no hidden input label into a reader
  described as blind or record-only.

  **Status: OPEN.** Evidence: [PIN.md](PIN.md). All clauses run on Reciprocal Seam. The pin decision is open and no tagged publication commit holds this folder.

- **D3. Timing is genuine.** Design, code, inputs, seeds, controls and numeric gates were frozen before the
  claimed confirmatory run, with pushed-history evidence and the applicable upstream task registration. Earlier
  pilots and discoveries are disclosed. Historical reproduction is labelled as such and never backdated into a
  prospective test; amendments preserve the original record.

  **Status: OPEN.** Evidence: [DESIGN.md](DESIGN.md#what-was-known-before-the-runs). All results are retrospective; no pushed pre-run record or upstream task exists. Nothing is backdated.

- **D4. Execution matches the claim.** Receipts bind the frozen source and inputs. Literal native calls,
  enumeration, matrix powers and sampled histories are distinguished, and any compression has a checked equivalence
  argument.

  **Status: PASS.** Evidence: [RECEIPT.json](RECEIPT.json). Receipts bind the camera aperture and the catalogue inputs by SHA-256. Exact rational arithmetic throughout; the path counts are labelled as seeded draws.

- **D5. Full outcomes retained.** Failures, timeouts, invalid and complement outcomes and failed alternatives stay
  available. Statistical claims state uncertainty, selection and power; finite samples establish no universal claim
  without the required proof. Composed instruments retain upstream as well as terminal failures. Numerical comparison
  centres and trace drift are distinguished from positive physical outcome laws, with gain and conditioning bounds
  where required.

  **Status: PASS.** Evidence: [CONTROLS.md](CONTROLS.md). Every specimen, shell, launch and control outcome is kept, including the shell miss and the 24 of 126 bookings whose double an earlier contact consumes.

- **D6. A returning row resolves the recorded objection.** Cite the decision, the route taken and the
  evidence that meets the stated objection. For a choice that held the mark, show what fixes it independently
  or what removes the dependence. Give the A6 finding for each replacement. Where one setting can mask another,
  give the matched comparison across both. An unresolved replacement keeps the row on HOLD.

  **Status: N/A.** Row 20 is not a returning row.

### E. A reviewer can inspect and reproduce the submitted evidence

- **E1. Small offline check.** A reviewer can read the complete primary execution path and its bounded inputs.
  The headline reproduces in under 60 seconds, with command, environment, runtime and exit status recorded. A
  download-and-execute wrapper does not satisfy this item. Failed scientific gates produce a nonzero exit, verified
  by mutations of the actual checks. Verification preserves saved evidence, and an explicit first-record mode is
  distinguished from read-only replay.

  **Status: PASS.** Evidence: [RECEIPT.json](RECEIPT.json), [headline.py](headline.py). `python3 -I -B openwave/20/headline.py` exits 0 in under one second with the standard library; a changed data value in a scratch copy exits 1; the built-in negative controls are rejected. Verification reads the saved receipts and writes nothing.

- **E2. Clean replay and custody.** A clean copy of the submitted commit reproduces the reported results, and
  manifest verification passes. Portability accommodations and provenance limitations are explicit and reviewed.

  **Status: OPEN.** Evidence: [PIN.md](PIN.md). No published commit holds this folder; no clean-copy replay of one exists. The manifest verifies in the building worktree.

- **E3. Scientific adversarial review.** For each scientific claim, Codex attempts to refute the interpretation,
  reproduces or independently checks the headline, and tests a relevant competing law or counterexample. The record
  holds its verdict, the evidence and the producer components the audit used.

  **Status: OPEN.** No independent adversarial review of this package exists.

- **E4. Mandatory Codex audit.** Codex records a verdict on the exact outgoing version of every submission. The
  audit binds the applicable candidates and manifests, the claim wording, the attachments, the diff and the
  pull-request text. An award request also records the complete G6 audit and the applicable G0 to G8 confirmations.
  A second Codex worker within the project can perform the independent audit. Each blocking finding is resolved and
  its retest recorded.

  **Status: OPEN.** No audit binds an outgoing version.

- **E5. Repository checks pass.** The packet files, manifests, the candidate's `EVALUATION.json`, its entry in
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

  **Status: OPEN.** Evidence: [RECEIPT.json](RECEIPT.json). `tools/check_private_links.py` exit 0; `tools/check_docs_policy.py` exit 0 (it scans docs/ only); `python -m model evaluate --check` exit 1 on that day on an evidence path of another row's package, unrelated to row 20, and exit 0 in the commit that adds this package; `pytest` on `row_20` 14 passed; `pytest` on the whole openwave folder not run.

- **E6. The replay is the authors' own route.** The filed replay builds its operators from the pinned data and
  the equations of the method note and imports no reviewer script. The independence statement lists every imported
  module. Each step from the pinned law to the computed model has a small exact check or is named as outside the
  claim.

  **Status: PASS.** Evidence: [headline.py](headline.py). Imports: copy, fractions, hashlib, json, math, pathlib, sys. No research or reviewer module is imported. The step from the law to the receipts is the research scripts', named in the method note.

### F. Final submission and release

- **F1. Text matches the evidence.** Task, method note, receipt, proposed cell and pull-request description agree
  on candidate, result, supplied ingredients, limitations and requested mark. The cell meets the 65-word limit.
  Official decisions are attributed to the maintainers. The simulator URL was opened and the view, law and
  observable named for each row were verified. Any claimed continuum limit carries its derivation and hypotheses.
  Remaining criteria and anticipated acceptance are identified as research goals. Counts drawn from a computed law
  are labelled as draws, and the probability carries the claim. Every number word, dimension and name agrees with
  the specification, and the method note carries its `**Scope**:` line.

  **Status: OPEN.** Evidence: [PR.md](PR.md), [CELL.md](CELL.md), [METHOD_NOTE.md](METHOD_NOTE.md). Producer check: texts agree on candidate, result, supplied pieces and HOLD; cell 63 words; scope line present. The Collider URL answered HTTP 200; its view, law and observable were not verified.

- **F2. Outgoing diff and source reviewed.** The final OpenWave diff, pull-request text, paths, existing links
  and contribution requirements are checked against the intended base. The source files at the commit of this
  repository named in the pull request match the bound manifest, trace to the candidate, and pass the documented
  checks from a clean copy using only reviewer-accessible inputs and dependencies. The planned source link names
  that commit. Concurrent work is preserved.

  **Status: OPEN.** No outgoing OpenWave diff or publication commit exists.

- **F3. Completed audit record signed.** The Codex auditor records the disposition of A1 through F2, with
  evidence for every applicable check and a reason for each `N/A`. All applicable checks through F2 pass. Producer and
  auditor identify the exact reviewed packet and outgoing diff, and the completed checklist is included or linked in
  the draft.

  **Status: OPEN.** No auditor has signed a record of A1 to F2 for an exact version.

- **F4. Owner authorization covers this version.** The owner's final authorization for the audited version and
  the actions it covers are recorded: pushing the source commit if it is unpublished, and opening the OpenWave pull
  request in the same release. The public commit is verified anonymously against the audited manifest before the
  pull request opens, and both immutable links are recorded after filing.

  **Status: OPEN.** No owner authorization for this version is recorded.

## Filing gates

| Gate | Disposition |
| --- | --- |
| G0 design | Written: [DESIGN.md](DESIGN.md). No independent design review. |
| G1 terms before the run | OPEN. Unfiled drafts only ([TASK_DRAFT.md](TASK_DRAFT.md), [PREREG_DRAFT.json](PREREG_DRAFT.json)); every result was known before them. |
| G2 execution | Retrospective receipts and the headline run record: [RECEIPT.json](RECEIPT.json). |
| G3 controls | [CONTROLS.md](CONTROLS.md); (a) not run on the row 20 object; (b) planted A + B/r detected; (c) voltage gates are identities; (d) one statistical statement, the path bank. |
| G4 reproduction | [headline.py](headline.py) exit 0 under one second; [MANIFEST.sha256](MANIFEST.sha256) verifies. |
| G5 method note and cell | [METHOD_NOTE.md](METHOD_NOTE.md) with scope line; [CELL.md](CELL.md), 63 words. |
| G6 independent scientific review | OPEN. No audit of an exact outgoing version. |
| G7 one candidate | OPEN. Reciprocal Seam is not the official pin; the pin move is the owner's decision ([PIN.md](PIN.md)). |
| G8 full criterion | OPEN. Inverse distance on surveyed ranges, far field and strength are not carried ([CLAUSES.md](CLAUSES.md)). |
| G9 filed | OPEN. Nothing is filed. |

## Row verdict

**HOLD.** Reason: the evidence supports a partial mark at most. The voltage is fixed by the declared seam rule and meter; the inverse-hop profile misses the held shells on the enrolled-hop ruler; no independently surveyed range, far-field reading or derived strength exists; ledger lines A6 are open; G1, G6, G7 and F4 are open. What would clear it: an observer's own range fixed before any potential is read, on whose shells the flux crosses an area growing as range squared, with held shells that follow 1/R; the field acting on a carried second charge; a coupling that follows from the mechanism; dated records for the open ledger lines; then registration, an independent audit of the exact outgoing version and the owner's authorization.

| Decision | Record |
| --- | --- |
| Mandatory audit | Pending |
| Final diff review | Pending |
| Row verdict | HOLD (producer) |
| Package verdict | HOLD (producer) |
| Owner release (F4) | Pending |
| Sending status | Not ready to send |
| Filed row | None |
