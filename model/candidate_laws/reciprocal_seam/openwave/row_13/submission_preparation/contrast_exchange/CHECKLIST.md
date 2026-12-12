# Row 13 mandatory checklist

Local grade: **Partial** ([AUDIT.md](AUDIT.md), the independent audit of 8 December 2026). Filing: **HOLD**. Item A6 is FAIL, and the items marked OPEN in the disposition keep a full-credit request on HOLD. This checklist is the full master copy, followed by the item-by-item disposition; the repository master remains unchanged. The session that produced the package has assembled the evidence; an outgoing-version auditor signs only after reviewing the bound packet.

Keep this master unchecked. Copy it into the row's packet as `CHECKLIST.md`, complete it against the exact outgoing
material, and retain it with the audit. Use the scientific checks at the scope of the requested decision.

### Identify the submission

| Field | Required entry |
| --- | --- |
| Requested decisions | Full credit (✅) on one row's complete official criterion, plus any accompanying pin change. |
| Rows and claims | The literal criterion, the dated upstream mark, the precise claim, the requested mark, the supplied inputs and the open clauses of each row. |
| Law and evidence | The pin, the proposed immutable pin if any, the reason for the correction, the packet paths and the manifest hashes. |
| Public source of a row filing | The commit of this repository that carries the sources, the row's directory under `openwave/`, the manifest of the exact publication files, and the commands that reproduce the row from a clean copy of that commit. |
| Simulator | The public URL, the mode or view, the implementation and the observable it demonstrates for each row. |
| Outgoing version | Destination, base and head or exact diff hash, path and hash of the pull-request text, and attachment digests. |
| Participants | Producer, Codex auditor, integrator and owner. |
| Review record | Date, time zone, audit path and the completed checklist. |

A result pull request covers one row and any required candidate correction. Use one entry per item and per
affected claim. If a demonstration uses an implementation other
than the row run, identify both sources and what each establishes.

### Apply the checklist

- **All submissions.** Codex audits the final diff, the pull-request text, the links and the attachments in a
  dedicated pass. A separate Codex reviewer can audit work that Codex produced within the project. Codex owns the row
  and package verdicts. The owner records the authorization to send under F4.
- **Scientific decisions.** Apply A to E to every scientific claim at its stated scope, with the evidence for each
  clause and the limitations of the instrument or model. Approval requires the law to meet the complete criterion,
  an explicit Codex expectation of full credit (✅), and a full-packet G6 audit. A scoped or partial result stays on
  HOLD.
- **Prospective work.** Check the proposed inputs, gates and controls before the run that is to claim a cell. A
  registration-only row proposal stays on HOLD until the full criterion is demonstrated and the packet requests full
  credit. Record any earlier draw as historical and disclose what was known. An evidence-only or negative report
  needs reliable measurement, complete outcomes and a reproducible result for the claim presented.
- **Administrative work.** Audit the exact edit and every factual or scope claim it contains. Name the scientific
  checks outside that scope, with a reason.
- **Auditor verdict.** Record `PASS`, `FAIL`, `OPEN` or `N/A` for each item, with an evidence path or commit, the
  observed result, the auditor and the date. Codex confirms each scope exemption. It marks the exact row and version
  **SUBMITTABLE** only when every criterion clause warrants full credit and every applicable item from A1 to F3
  passes. A failed or open applicable item, or missing evidence, means **HOLD**, recorded with its reason and what
  would clear it. A revised or unaudited version needs its own verdict before release.
- **Combined submissions.** Check the shared pin, the cover and the other common material of the actual pull request.
  The package is submittable when every included row and every shared part clears its applicable checks. Recheck the
  affected items when a held row is removed and the package is revised. Record the owner's authorization under F4
  separately from the auditor verdict.

### A. The claim meets the actual criterion

For a theorem-backed claim, trace each published clause to the conclusion it requires. Record which hypothesis the experiment discharges and what establishes the other hypotheses. Credit a complete chain and identify the first unsupported implication of an incomplete one.

- [ ] **A1. Terms read together.** The exact row clauses, the M10 admission terms and every applicable maintainer
  decision are cited with their versions. "Static" and another column's precedent do not waive the own-process
  rule.
- [ ] **A2. Evidence per clause.** Each claimed clause has an evidence-linked assessment: full, weaker, absent or
  negative. The requested mark follows that assessment, and for approval every criterion clause warrants full
  credit. The record says which properties follow from the process and lists every supplied ingredient. A weaker or
  absent clause leaves the row on HOLD.
- [ ] **A3. Law contribution established.** For each claimed property, the record states what the dynamics
  contributes and shows that the headline is not guaranteed by the alphabet, preparation, geometry, calibration or
  decoder. Native execution alone does not satisfy this item.
- [ ] **A4. Operational interpretation supported.** The chain from the process to observer records, observable and
  physical interpretation is explicit and checked. Hidden simulator state is confined to labelled audits. Calling a
  quantity charge, energy or spin is supported by the claimed tests. A reference signal is coupled to the actual
  source or its retained measured outcome; source-independent calibration alone is insufficient. Where a compiler
  consumes a derived source operator or coefficient, both its derivation and its faithful implementation are
  checked, and reading back the programmed value counts as no independent physical test.
- [ ] **A5. Existing work and limits retained.** Relevant established results, theorem hypotheses, prior failures
  and dependencies are read and cited. Neither positive nor negative conclusions exceed the tested domain. The search
  of this repository and of earlier studies for the same question is recorded with paths and commit, and every
  quotation was checked at its source.
- [ ] **A6. Every outcome-deciding choice is forced or independent.** For each line of the section 3 ledger,
  check the control or proof. Where the row turns on the choice, cite the passage that fixed it. For a selection
  rule, trace its inputs, constraints and tie-breaks to their sources and check what they actually fix. Record
  `FAIL` for a deciding choice selected for the target. Record `OPEN` if dependence is unresolved or the origin
  of a deciding choice is unknown. Either finding puts the full-credit request on HOLD.
- [ ] **A7. The object and the property are named.** For a composite or prepared object, each part and each piece of
  the preparation was removed in turn, and the record says which the result needs. The claim names the smallest
  object and the exact property. No question whose answer decides the mark is left to the reviewers.

### B. The headline can fail for the right reason

- [ ] **B1. Falsifying outcome specified for every claim.** The record answers **"What possible run outcome would
  falsify each claim?"** Before the claimed run, it records for each scientific claim the counterexample or outcome
  representable in the test domain, the measured quantity and detector, and the exact rejection condition or
  statistical threshold, with evidence that the detector can register the relevant effect. Proof counterexamples,
  statistical rejection and inconclusive timeouts are distinguished. A corrupted-input failure or a gate guaranteed
  to pass by construction does not fulfil this item for a claim of dynamical emergence.
- [ ] **B2. Relevant alternative law tested.** The same observer and readout test an appropriate changed law on the
  claimed object. The result separates the target property from the competing law, with the relevant geometry and
  symmetry preserved. A changed magnitude alone does not establish a return-period claim.
- [ ] **B3. Detector and identities audited.** Planted effects are detected; integrity mutations and identities are
  listed separately. An impossible half charge, a planted phase or a corrupted file receives no emergence credit.
  Aliased readings are resolved without inserting the claimed answer.
- [ ] **B4. Coherence dependence stated.** Each claim says whether it uses classical branch statistics, coherent
  amplitudes or a conditional reconstruction, with the supporting calculation or control. Coherence is never
  credited because another component of the package uses it.
- [ ] **B5. Records of a run.** A claim about what observers read is shown on the records of single runs, and a mean
  over runs is labelled as a mean. Where the two differ, as for integer currents against a mean field, the claim
  states which one it uses. A claimed force names the event that reads the records and the control that scrambles
  them.
- [ ] **B6. Controls change the claimed property.** Every filed control was run. Each changed-law control gives
  another answer on the property as claimed; a control that returns the same headline is reported as such and the
  claim is narrowed to the part that changes. The observable is reported beyond the claimed window, and each
  property that one reading combines is reported.

### C. Calibration and the review objections are resolved at the claimed scope

- [ ] **C1. Inputs do not validate themselves.** All measured constants, fitted choices, scales and selection
  decisions are listed. Every calibrated claim identifies the independent test left after fitting and reports its
  outcome, misses included. Clocks, units and composition conventions agree. Conditional acceptance and the complete
  implementation error are propagated into the reported interval of the observable; floating-point residuals do not
  replace that interval.
- [ ] **C2. Row 1, if claimed.** The evidence follows a route the review supports to law-selected units or a genuine
  configuration invariant. Supplied integrality and equivalent load-vector topology earn no quantization credit.
  Density and background limits are explicit, and known counterexamples are kept.
- [ ] **C3. Row 2, if claimed.** State selection is attributable to the dynamics beyond the preparer's choice, with
  holding or return demonstrated. The anchored energy passes either separated-copy additivity or an unanchored
  prediction compared with measurement. Lower modes and any separated-pair excess have evidence-linked dispositions.
  A transfer eigenray or an additive record cost alone is insufficient.
- [ ] **C4. Row 7, if claimed.** The evidence defeats the symmetry-preserving alternative. The supported route is
  either dynamical antipodal identification that retains directional information, or a full-turn sign and two-turn
  return measured by interference with finer turns. Even readers, vacuum erasure and planted phases are excluded as
  explanations of the claimed success.
- [ ] **C5. Review questions answered.** Every applicable prior criticism has a disposition and evidence. A
  follow-up to the M10.2 review answers its three questions: possible falsifiers, actual coherence dependence, and
  the separated-pair excess. A follow-up to the M10.3 or M10.4 review answers theirs: what fixed the piece the
  outcome turns on, which property the row claims, and what the object needs. Any remaining issue lies outside the
  requested claim and is explicitly scoped; a blocker is never relabelled as a caveat to obtain partial credit.
- [ ] **C6. Space, if claimed.** Three directions and a distance rest on the candidate's position record and its
  far-field reading, with the limits of the rank-three theorem stated. A count of cells, a growth exponent, a
  spectral dimension or a declared three-dimensional routing earns no credit for dimension.
- [ ] **C7. Row 4, if claimed.** The piece the persistence turns on passes A6, on the route the standing decision
  names. The claim states binding or persistence and the object it holds for. Each addressed operation of the
  preparation and the detector is checked as an operation of the law or is named as outside the claim. The record of
  every choice matches what the review found for the ✅ cell of another column: logged with its reason before the
  run, with no selection for persistence.

### D. One candidate and a traceable experiment

- [ ] **D1. Complete candidate bound.** Law, state, preparation, scheduler, controller, memory, read and reset
  operations, decoder and outcome alphabet are specified, and changed protocols are registered as new candidates
  with ancestry. The schedule is stated as a partial order of events or as local clocks, every schedule-dependent
  number of the claim was computed under it, and any dependence on a count of the events of the whole carrier is
  stated.
- [ ] **D2. No borrowed successes.** All claimed clauses run on the same candidate, with any common-source join
  implemented and tested. The source commit is retrievable and preserved, and a different tree of the main branch
  cannot replace it. Any pin proposal has the owner's recorded decision. A whole-object claim checks the joint state
  and observable, including correlations and one common physical transformation; matching marginals or separate
  relabelings are insufficient. Removed preparation assumptions do not reappear in the observer's references, inputs
  or controller. Random seeds, lookup tables, file names and run order leak no hidden input label into a reader
  described as blind or record-only.
- [ ] **D3. Timing is genuine.** Design, code, inputs, seeds, controls and numeric gates were frozen before the
  claimed confirmatory run, with pushed-history evidence and the applicable upstream task registration. Earlier
  pilots and discoveries are disclosed. Historical reproduction is labelled as such and never backdated into a
  prospective test; amendments preserve the original record.
- [ ] **D4. Execution matches the claim.** Receipts bind the frozen source and inputs. Literal native calls,
  enumeration, matrix powers and sampled histories are distinguished, and any compression has a checked equivalence
  argument.
- [ ] **D5. Full outcomes retained.** Failures, timeouts, invalid and complement outcomes and failed alternatives stay
  available. Statistical claims state uncertainty, selection and power; finite samples establish no universal claim
  without the required proof. Composed instruments retain upstream as well as terminal failures. Numerical comparison
  centres and trace drift are distinguished from positive physical outcome laws, with gain and conditioning bounds
  where required.
- [ ] **D6. A returning row resolves the recorded objection.** Cite the decision, the route taken and the
  evidence that meets the stated objection. For a choice that held the mark, show what fixes it independently
  or what removes the dependence. Give the A6 finding for each replacement. Where one setting can mask another,
  give the matched comparison across both. An unresolved replacement keeps the row on HOLD.

### E. A reviewer can inspect and reproduce the submitted evidence

- [ ] **E1. Small offline check.** A reviewer can read the complete primary execution path and its bounded inputs.
  The headline reproduces in under 60 seconds, with command, environment, runtime and exit status recorded. A
  download-and-execute wrapper does not satisfy this item. Failed scientific gates produce a nonzero exit, verified
  by mutations of the actual checks. Verification preserves saved evidence, and an explicit first-record mode is
  distinguished from read-only replay.
- [ ] **E2. Clean replay and custody.** A clean copy of the submitted commit reproduces the reported results, and
  manifest verification passes. Portability accommodations and provenance limitations are explicit and reviewed.
- [ ] **E3. Scientific adversarial review.** For each scientific claim, Codex attempts to refute the interpretation,
  reproduces or independently checks the headline, and tests a relevant competing law or counterexample. The record
  holds its verdict, the evidence and the producer components the audit used.
- [ ] **E4. Mandatory Codex audit.** Codex records a verdict on the exact outgoing version of every submission. The
  audit binds the applicable candidates and manifests, the claim wording, the attachments, the diff and the
  pull-request text. An award request also records the complete G6 audit and the applicable G0 to G8 confirmations.
  A second Codex worker within the project can perform the independent audit. Each blocking finding is resolved and
  its retest recorded.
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
- [ ] **E6. The replay is the authors' own route.** The filed replay builds its operators from the pinned data and
  the equations of the method note and imports no reviewer script. The independence statement lists every imported
  module. Each step from the pinned law to the computed model has a small exact check or is named as outside the
  claim.

### F. Final submission and release

- [ ] **F1. Text matches the evidence.** Task, method note, receipt, proposed cell and pull-request description agree
  on candidate, result, supplied ingredients, limitations and requested mark. The cell meets the 65-word limit.
  Official decisions are attributed to the maintainers. The simulator URL was opened and the view, law and
  observable named for each row were verified. Any claimed continuum limit carries its derivation and hypotheses.
  Remaining criteria and anticipated acceptance are identified as research goals. Counts drawn from a computed law
  are labelled as draws, and the probability carries the claim. Every number word, dimension and name agrees with
  the specification, and the method note carries its `**Scope**:` line.
- [ ] **F2. Outgoing diff and source reviewed.** The final OpenWave diff, pull-request text, paths, existing links
  and contribution requirements are checked against the intended base. The source files at the commit of this
  repository named in the pull request match the bound manifest, trace to the candidate, and pass the documented
  checks from a clean copy using only reviewer-accessible inputs and dependencies. The planned source link names
  that commit. Concurrent work is preserved.
- [ ] **F3. Completed audit record signed.** The Codex auditor records the disposition of A1 through F2, with
  evidence for every applicable check and a reason for each `N/A`. All applicable checks through F2 pass. Producer and
  auditor identify the exact reviewed packet and outgoing diff, and the completed checklist is included or linked in
  the draft.
- [ ] **F4. Owner authorization covers this version.** The owner's final authorization for the audited version and
  the actions it covers are recorded: pushing the source commit if it is unpublished, and opening the OpenWave pull
  request in the same release. The public commit is verified anonymously against the audited manifest before the
  pull request opens, and both immutable links are recorded after filing.

### Completion record

Fill one row per item and per affected claim; the first row is a template.

| Item / row / claim | Status | Evidence and observed result | Reviewer and date |
| --- | --- | --- | --- |
| A1 / … | OPEN | Required source and comparison pending | Pending |

| Decision | Required record |
| --- | --- |
| Mandatory Codex audit | Auditor, scope, pin and evidence hashes if applicable, checks performed, verdicts on each claim or requested change, open findings |
| Final diff review | Codex auditor, exact diff or commit, hashes of the pull-request text and attachments, review date |
| Codex row verdict | **SUBMITTABLE** requires the scope "full criterion" and the expected credit "full" for each row, with clause-by-clause evidence in the audit. Otherwise **HOLD** with its blocker. |
| Codex package verdict | **SUBMITTABLE** or **HOLD** for the exact row diff, cover and any accompanying pin proposal. The row verdict may cover its packet when all these materials are included in the audit. |
| Owner release (F4) | Pending, or the owner's authorization reference, the exact version and the date |
| Sending status | **READY TO SEND** when Codex has marked the package **SUBMITTABLE** and F4 records the owner's authorization for that version |
| Filed row | Public source commit URL, verification of the published files, pull-request URL and filing date |

The maintainers' decision and any official cell award are recorded apart from this pre-submission record, and only
after the maintainers decide.


## Exact packet disposition

“Session” is the session that produced the package. Its entries are its own checks and no independent review. “Audit” is the independent audit of 8 December 2026 ([AUDIT.md](AUDIT.md)). Every item the audit bears on carries the audited value.

| Item | Status | Evidence and observed result | Reviewer/date |
| --- | --- | --- | --- |
| A1 | PASS | The session read the original row, M10 terms and comparable judgments at a592cc61258c1f786aa7d8ceec5b17746bc5de3f, reconfirmed as the upstream default branch. | Session, 2026-12-08, Asia/Bangkok |
| A2 | OPEN | CLAUSES.md assesses each clause at the audited value: three clauses partial, the own-process clause not yet shown. No clause warrants full credit. | Audit, 2026-12-08 |
| A3 | OPEN | The contrast term of the commissioned generator contributes the below-breakup sector: the exchange-only control accepts zero classes. The singlet signature is conserved by symmetry, and the acceptance 1/5 is an identity of the singlet space. A contribution of the registered services is not yet shown: the registered primary service is the identity on this sector. | Audit, 2026-12-08 |
| A4 | OPEN | METHOD_NOTE.md and PREMISES.md give the chain from native complete records and the inherited dictionary to the bound. The pair reading identifies the conserved singlet sector and no three constituents. The class means are computed expectation values. | Audit, 2026-12-08 |
| A5 | PASS | PIN.md, SOURCE_INPUTS.json and the session's review retain prior failures and hypotheses. | Session, 2026-12-08 |
| A6 | FAIL | The coupling 8 decides the outcome: the census accepts no charged class at κ ≤ 4. The value comes from the contrast-memory sweep of 21 November 2026 and the pair-persistence programme, whose target is binding and persistence of loads. The registered whole-stock exchange is the same operation for every even κ and does not fix it (PIN.md). | Audit, 2026-12-08 |
| A7 | OPEN | With colour removed (all-red and maximally mixed controls) the same 5,985 and 32,760 classes are accepted, and with the exchange term removed the certificate still holds. The smallest object the result needs is a compact cluster of seven or eight loads. A three-quark object is not yet shown to be needed. | Audit, 2026-12-08 |
| B1 | PASS | DESIGN.md, CONTROLS.md and TASK_DRAFT.md specify scientific counterexamples; present work is retrospective. | Session, 2026-12-08 |
| B2 | PASS | headline.py evaluates the same full source census at κ = 0 with the same alphabet and reader; zero below-breakup classes. The audit's coupling sweep finds no accepted charged class at κ ≤ 4. | Session and audit, 2026-12-08 |
| B3 | PASS | Native current integrity check is separate from dephasing (C2 6) and exchange-only controls. | Session, 2026-12-08 |
| B4 | PASS | The singlet reading uses coherent amplitudes: dephasing changes C2 from 0 to 6. The below-breakup classification does not: a maximally mixed colour control is accepted in the same classes. | Audit, 2026-12-08 |
| B5 | OPEN | The class means and the bounds are computed expectation values and exact probability laws, labelled as such. No record of a single run carries the claim. | Audit, 2026-12-08 |
| B6 | OPEN | The exchange-only control changes the below-breakup classification. The all-red and maximally mixed colour controls return the same accepted classes, a result against a colour-specific binding claim. The claim is narrowed to the colour-blind bound (CELL.md). | Audit, 2026-12-08 |
| C1 | OPEN | PIN.md lists the inherited coefficients and dictionary; arithmetic is exact and all conditioning is explicit. The coupling 8 is selected in a programme with the same target, and no test independent of that selection remains for the binding property. | Audit, 2026-12-08 |
| C2 | N/A | This packet concerns only row 13; no separate row 1, 2, 4, 7 or spatial-dimension award is requested. | Session, 2026-12-08 |
| C3 | N/A | This packet concerns only row 13; no separate row 1, 2, 4, 7 or spatial-dimension award is requested. | Session, 2026-12-08 |
| C4 | N/A | This packet concerns only row 13; no separate row 1, 2, 4, 7 or spatial-dimension award is requested. | Session, 2026-12-08 |
| C5 | OPEN | The M10.3 and M10.4 questions have audited answers that hold the mark: the coupling the outcome turns on comes from a programme with the same target, the property shown is a colour-blind binding bound, and the object the result needs is a compact cluster of seven or eight loads. | Audit, 2026-12-08 |
| C6 | N/A | This packet concerns only row 13; no separate row 1, 2, 4, 7 or spatial-dimension award is requested. | Session, 2026-12-08 |
| C7 | N/A | This packet concerns only row 13; no separate row 1, 2, 4, 7 or spatial-dimension award is requested. | Session, 2026-12-08 |
| D1 | OPEN | PIN.md, DESIGN.md and METHOD_NOTE.md specify source, work collars, material exposure, primary compatibility, held face clock and complete outcomes. The Reciprocal Seam specification registers no many-body continuous exposure, and no candidate registration with ancestry carries the commissioned generator. | Audit, 2026-12-08 |
| D2 | OPEN | Candidate consistency is open (cautions 7.7 and 7.21): the generator is registered on the contrast-memory law and in the joined-seam experiment. No owner decision and no pin move are recorded. The public package commit and the adoption record are filing steps. | Audit, 2026-12-08 |
| D3 | OPEN | Unsigned PREREG and task draft only. No upstream registration or confirmatory run has occurred. | Session, 2026-12-08 |
| D4 | PASS | RECEIPT.json and method distinguish native acquisition, full-column actions, exact enumeration and algebraic inference. | Session, 2026-12-08 |
| D5 | PASS | All 64 source outcomes and complete refusal probabilities are retained; full research energy-selector complements are bound separately. | Session, 2026-12-08 |
| D6 | OPEN | The M10.3 decision reads the coupling of the law as a choice that answers to its row. This row uses the same coupling without refitting, and nothing fixes it independently of binding and persistence (A6). | Audit, 2026-12-08 |
| E1 | PASS | headline.py clean-copy standard-library-only replay passed in 3.469 seconds; default is read-only and exact gates raise on failure. The audit reran it on a byte copy with exit 0. | Session and audit, 2026-12-08 |
| E2 | OPEN | Clean temporary-copy replay passed; replay from the future published commit awaits that actual commit. | Session, 2026-12-08 |
| E3 | PASS | The independent audit of 8 December 2026 reran the package checks and the research verifiers, recomputed the census, the floors and the bounds without package imports, and tested other couplings and colour sources (AUDIT.md). Its verdict is Partial. The review in the package is written by the session that produced it and is no independent review. | Audit, 2026-12-08 |
| E4 | OPEN | No audit binds an exact outgoing version. The independent audit covers the package's evidence and does not support an expectation of full credit. | Audit, 2026-12-08 |
| E5 | OPEN | The audit reran the package's headline and manifest checks with exit 0. The repository-wide checks of this item are not rerun on this version. | Audit, 2026-12-08 |
| E6 | PASS | headline.py imports only standard-library modules and reconstructs the native operators from two bounded inputs. | Session, 2026-12-08 |
| F1 | OPEN | The package texts agree on the construction, the result, the supplied ingredients, the limits and the 61-word partial cell. No mark is requested. The session checked the live LDC row-13 and work-bay views at their stated scopes, and the package illustration is unpublished. Agreement with an outgoing task and pull-request text is open until an outgoing version exists. | Session and audit, 2026-12-08 |
| F2 | OPEN | Future public source commit and upstream focused diff do not yet exist. | Session, 2026-12-08 |
| F3 | OPEN | No outgoing-version audit is signed. | Session, 2026-12-08 |
| F4 | OPEN | No upstream posting or source push is performed by this package. No owner authorization is recorded. | Session, 2026-12-08 |

| Decision | Record |
| --- | --- |
| Local grade | Partial ([AUDIT.md](AUDIT.md)) |
| Scientific criterion | Partial on the continuous contrast and exchange generator, commissioned beside the registered services; the session's review is bound in SOURCE_INPUTS.json |
| Filing/package verdict | HOLD: A6 is FAIL and the items marked OPEN above are not cleared |
| Expected scientific credit | Partial (⚠️) |
| Actual upstream grade | No new grade recorded |
| Confirmatory run | Not executed; unsigned task/prereg only |
| Sending status | Not ready to send |
