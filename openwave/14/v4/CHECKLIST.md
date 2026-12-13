# OW-14 v4 · HOLD

Local application of [section 10](../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#10-mandatory-submission-checklist). The prompts below are reproduced from the submission template. A pass concerns only the stated scope.

### Identify the submission

| Field | Packet record |
| --- | --- |
| Decision | HOLD on row and package. No pin or award requested. |
| Claim | [OW-14, mobile charge profile](PR.md). Local Partial, expected ⚠️. Official Interval Echo remains separate. |
| Law and evidence | [Registered v4](PIN.md) · [Data](SOURCE_INPUTS.json) · [File hashes](MANIFEST.sha256) |
| Public source | [Research revision](PIN.md) and local draft `openwave/14/v4` |
| Simulator | [Atlas comparison](https://floatingpragma.ai/experiments/reciprocal-seam-v4-openwave-14.html) reads stored model probabilities, with an independent [offline replay](headline.py). |
| Outgoing version | None. The manifest covers the proposed text and inputs of this local package. |
| Participants | Codex prepared the packet. Separate Codex reviewers assessed the charge comparison. The owner controls filing. |
| Review | [Assessment](REVIEW.md), 14 December 2026, Asia/Bangkok |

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
- [x] **A2. Evidence per clause.** Each claimed clause has an evidence-linked assessment: full, weaker, absent or
  negative. The requested mark follows that assessment, and for approval every criterion clause warrants full
  credit. The record says which properties follow from the process and lists every supplied ingredient. A weaker or
  absent clause leaves the row on HOLD.
- [x] **A3. Law contribution established.** For each claimed property, the record states what the dynamics
  contributes and shows that the headline is not guaranteed by the alphabet, preparation, geometry, calibration or
  decoder. Native execution alone does not satisfy this item.
- [x] **A4. Operational interpretation supported.** The chain from the process to observer records, observable and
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
- [x] **A8. Reading, route and outcome clauses are split.** The design quotes the test and marks which words are the
  reading, which name a mechanism or a route and which make the reading an outcome. Every reading and every outcome
  clause has evidence under A2. The cell text states the candidate's own account and claims no named mechanism that
  the effective description does not derive. Where the mark depends on the split, the lower mark is expected.
- [ ] **A9. A theorem-led claim is read as the maintainers read it.** `PREMISES.md` lists every hypothesis of the
  cited theorem with its class: a record of the process with its receipt, a calibration, a supplied piece, a
  declaration or open. No hypothesis contains the conclusion. The statement stands beside the row's test as text
  and asks no less. The implied reading is taken once where an instrument of the same candidate resolves it, or its
  predicted size is stated beside that instrument's resolution.

### B. The headline can fail for the right reason

- [ ] **B1. Falsifying outcome specified for every claim.** The record answers **"What possible run outcome would
  falsify each claim?"** Before the claimed run, it records for each scientific claim the counterexample or outcome
  representable in the test domain, the measured quantity and detector, and the exact rejection condition or
  statistical threshold, with evidence that the detector can register the relevant effect. Proof counterexamples,
  statistical rejection and inconclusive timeouts are distinguished. A corrupted-input failure or a gate guaranteed
  to pass by construction does not fulfil this item for a claim of dynamical emergence.
- [x] **B2. Relevant alternative law tested.** The same observer and readout test an appropriate changed law on the
  claimed object. The result separates the target property from the competing law, with the relevant geometry and
  symmetry preserved. A changed magnitude alone does not establish a return-period claim.
- [x] **B3. Detector and identities audited.** Planted effects are detected; integrity mutations and identities are
  listed separately. An impossible half charge, a planted phase or a corrupted file receives no emergence credit.
  Aliased readings are resolved without inserting the claimed answer.
- [x] **B4. Coherence dependence stated.** Each claim says whether it uses classical branch statistics, coherent
  amplitudes or a conditional reconstruction, with the supporting calculation or control. Coherence is never
  credited because another component of the package uses it.
- [ ] **B5. Records of a run.** A claim about what observers read is shown on the records of single runs, and a mean
  over runs is labelled as a mean. Where the two differ, as for integer currents against a mean field, the claim
  states which one it uses. A claimed force names the event that reads the records and the control that scrambles
  them.
- [x] **B6. Controls change the claimed property.** Every filed control was run. Each changed-law control gives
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

- [x] **D1. Complete candidate bound.** Law, state, preparation, scheduler, controller, memory, read and reset
  operations, decoder and outcome alphabet are specified, and changed protocols are registered as new candidates
  with ancestry. The schedule is stated as a partial order of events or as local clocks, every schedule-dependent
  number of the claim was computed under it, and any dependence on a count of the events of the whole carrier is
  stated.
- [x] **D2. No borrowed successes.** All claimed clauses run on the same candidate, with any common-source join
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
- [x] **D4. Execution matches the claim.** Receipts bind the frozen source and inputs. Literal native calls,
  enumeration, matrix powers and sampled histories are distinguished, and any compression has a checked equivalence
  argument.
- [x] **D5. Full outcomes retained.** Failures, timeouts, invalid and complement outcomes and failed alternatives stay
  available. Statistical claims state uncertainty, selection and power; finite samples establish no universal claim
  without the required proof. Composed instruments retain upstream as well as terminal failures. Numerical comparison
  centres and trace drift are distinguished from positive physical outcome laws, with gain and conditioning bounds
  where required.
- [ ] **D6. A returning row resolves the recorded objection.** Cite the decision, the route taken and the
  evidence that meets the stated objection. For a choice that held the mark, show what fixes it independently
  or what removes the dependence. Give the A6 finding for each replacement. Where one setting can mask another,
  give the matched comparison across both. An unresolved replacement keeps the row on HOLD.

### E. A reviewer can inspect and reproduce the submitted evidence

- [x] **E1. Small offline check.** A reviewer can read the complete primary execution path and its bounded inputs.
  The headline reproduces in under 60 seconds, with command, environment, runtime and exit status recorded. A
  download-and-execute wrapper does not satisfy this item. Failed scientific gates produce a nonzero exit, verified
  by mutations of the actual checks. Verification preserves saved evidence, and an explicit first-record mode is
  distinguished from read-only replay.
- [ ] **E2. Clean replay and custody.** A clean copy of the submitted commit reproduces the reported results, and
  manifest verification passes. Portability accommodations and provenance limitations are explicit and reviewed.
- [x] **E3. Scientific adversarial review.** For each scientific claim, Codex attempts to refute the interpretation,
  reproduces or independently checks the headline, and tests a relevant competing law or counterexample. The record
  holds its verdict, the evidence and the producer components the audit used.
- [ ] **E4. Mandatory Codex audit.** Codex records a verdict on the exact outgoing version of every submission. The
  audit binds the applicable candidates and manifests, the claim wording, the attachments, the diff and the
  pull-request text. An award request also records the complete G6 audit and the applicable G0 to G8 confirmations.
  A second Codex worker within the project can perform the independent audit. Each blocking finding is resolved and
  its retest recorded.
- [ ] **E5. Repository checks pass.** The packet files, manifests, the candidate's `EVALUATION.json`, its entry in
  [openwave_criteria.json](../../../model/evaluation/openwave_criteria.json) and the review records agree. The packet's
  replay and tests pass, and these checks pass from the repository root, with their output attached:

  ```sh
  python -m model evaluate --check
  python tools/check_private_links.py
  python tools/check_docs_policy.py
  python -B -m pytest -q model/candidate_laws/<law>/openwave
  ```

  Submission-related violations are resolved; unrelated workspace diagnostics are identified separately. A clean
  checker replaces none of the scientific checks above. G9 waits for the actual upstream decision.
- [x] **E6. The replay is the authors' own route.** The filed replay builds its operators from the pinned data and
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

| Item | Status | Evidence and finding | Reviewer and date |
| --- | --- | --- | --- |
| A1 | OPEN | [Clauses](CLAUSES.md) and [pin](PIN.md) bind the row and column. Recheck admission and maintainer decisions on any outgoing version. | Codex, 14 Dec 2026 |
| A2 | PASS | [Clauses](CLAUSES.md) separate the intermediate shell from the positive rim, the core size and the unresolved mass order. | Codex, 14 Dec 2026 |
| A3 | PASS | [Controls](CONTROLS.md) show zero on the same neutral inventory and loss of the profile when records are copied after every visit. | Codex, 14 Dec 2026 |
| A4 | PASS | [Method](METHOD_NOTE.md) reads occupancy and flux differences on the same trials. The unit and path are supplied. | Codex, 14 Dec 2026 |
| A5 | OPEN | [Review](REVIEW.md) retains the reversed price comparison and the aperture failure. A full literature and precedent audit remains outstanding. | Codex, 14 Dec 2026 |
| A6 | OPEN | [Design](DESIGN.md) discloses prior knowledge, supplied preparations and an optional threshold chosen after inspection. No independent selection of the pair or aperture is established. | Codex, 14 Dec 2026 |
| A7 | OPEN | [Premises](PREMISES.md) specify all nine members, vacancy and parked companion. Minimality of the preparation and the identity of the composite remain open. | Codex, 14 Dec 2026 |
| A8 | PASS | [Clauses](CLAUSES.md) retain both readings. The [cell](CELL.md) claims only a prepared profile. | Codex, 14 Dec 2026 |
| A9 | N/A | [Method](METHOD_NOTE.md) reports simulated means directly. The finite inequality extends coverage within a supplied two-dimensional space. | Codex, 14 Dec 2026 |
| B1 | FAIL | [Design](DESIGN.md) gives retrospective falsifiers. Prospective rejection conditions were absent. | Codex, 14 Dec 2026 |
| B2 | PASS | [Changed rule](CONTROLS.md) keeps the launches, geometry and detector. The neutral centre changes sign by count 40. | Codex, 14 Dec 2026 |
| B3 | PASS | [Controls](CONTROLS.md) test all vacancy positions and both charge sums. [Mutations](test_headline.py) test arithmetic separately. | Codex, 14 Dec 2026 |
| B4 | PASS | [Unread copies](data/marked_charge.json) distinguish propagation with and without layout coherence. | Codex, 14 Dec 2026 |
| B5 | OPEN | [Method](METHOD_NOTE.md) specifies a single-trial reading and reports means. This packet includes no individual sampled histories. | Codex, 14 Dec 2026 |
| B6 | PASS | [Controls](CONTROLS.md) compare both guides, the first unchanged reading, later losses and the trial at 400 counts. | Codex, 14 Dec 2026 |
| C1 | OPEN | [Premises](PREMISES.md) describe error budgets and prescribed units. Independent physical calibration and validation of preparation choices remain open. | Codex, 14 Dec 2026 |
| C2 | N/A | [Scope](CLAUSES.md) excludes row 1. Charges are declared. | Codex, 14 Dec 2026 |
| C3 | N/A | [Scope](CLAUSES.md) excludes row 2. No mass in physical units is claimed. | Codex, 14 Dec 2026 |
| C4 | N/A | [Scope](CLAUSES.md) excludes row 7. | Codex, 14 Dec 2026 |
| C5 | OPEN | [Review](REVIEW.md) tests the inventory, charge offset and aperture. The source identity and common mass reference remain open. | Codex, 14 Dec 2026 |
| C6 | N/A | [Method](METHOD_NOTE.md) counts path links only. No claim of spatial dimension or physical distance. | Codex, 14 Dec 2026 |
| C7 | N/A | [Scope](CLAUSES.md) excludes a row 4 verdict. | Codex, 14 Dec 2026 |
| D1 | PASS | [Source hashes](SOURCE_INPUTS.json), [method](METHOD_NOTE.md) and [premises](PREMISES.md) bind the rule, preparations, visits and readout. | Codex, 14 Dec 2026 |
| D2 | PASS | [Pin](PIN.md) distinguishes the official column and the v3 reference. The archived path supplies contacts only. | Codex, 14 Dec 2026 |
| D3 | FAIL | [Registration record](PREREG.json) is retrospective. Confirmatory work would require a new prospective gate. | Codex, 14 Dec 2026 |
| D4 | PASS | [Method](METHOD_NOTE.md) distinguishes the full propagation checks from the [offline arithmetic](RECEIPT.json). | Codex, 14 Dec 2026 |
| D5 | PASS | [Readings](data/mobile_charge.json) retain all shells and both charges. [Controls](CONTROLS.md) include the wider core and reversed price order. | Codex, 14 Dec 2026 |
| D6 | OPEN | [Pin](PIN.md) involves a different law from the official column. Any return requires review of that change. | Codex, 14 Dec 2026 |
| E1 | PASS | [Receipt](RECEIPT.json) records the bounded arithmetic. [Tests](test_headline.py) exercise failed inequalities and missing or altered inputs. | Codex, 14 Dec 2026 |
| E2 | OPEN | [Receipt](RECEIPT.json) confirms two identical outputs. An outgoing commit and its separate clean replay are pending. | Codex, 14 Dec 2026 |
| E3 | PASS | [Review](REVIEW.md) describes the independent propagation and mixed comparison. [Controls](CONTROLS.md) include a changed rule and the limitations on interpretation. | Codex, 14 Dec 2026 |
| E4 | OPEN | [Review record](REVIEW.json) has no exact outgoing version or release audit. | Codex, 14 Dec 2026 |
| E5 | OPEN | [Replay](PR.md#recompute-the-result) applies to this draft. Attach all repository checks for any outgoing version. | Codex, 14 Dec 2026 |
| E6 | PASS | [Replay](headline.py) uses argparse, hashlib.sha256, json, math.pi and pathlib.Path. Full propagation is a separate check. | Codex, 14 Dec 2026 |
| F1 | OPEN | [Draft](PR.md) requests no award. No upstream task or final cover has been reviewed. | Codex, 14 Dec 2026 |
| F2 | OPEN | [Review record](REVIEW.json) has no outgoing diff. | Codex, 14 Dec 2026 |
| F3 | OPEN | [Review record](REVIEW.json) has no signed release audit. | Codex, 14 Dec 2026 |
| F4 | OPEN | [Review record](REVIEW.json) has no owner authorization to file. | Codex, 14 Dec 2026 |

**Row and package remain on HOLD.** No outgoing version exists. [File hashes](MANIFEST.sha256) bind the local draft. The [audit record](REVIEW.json) tracks the remaining review and authorization steps.
