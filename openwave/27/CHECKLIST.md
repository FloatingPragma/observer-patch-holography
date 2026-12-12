# OW-27 mandatory submission checklist

**HOLD. Expected official mark 🚧.** Copied from the [RER submission guidelines, section 10](https://github.com/FloatingPragma/observer-patch-holography/blob/231328679688bf44245ea33c9bbb2c4f2a4cca82/docs/OPENWAVE_SUBMISSION_GUIDELINES.md#10-mandatory-submission-checklist). Codex assessed every item below on 9 December 2026, Asia/Bangkok. PASS applies to the narrow, retrospective spherical-construction result.

| Identification | Exact object reviewed |
| --- | --- |
| Decision | Internal evidence package, Demonstrated on the published-record spherical-dust construction. Full credit is on HOLD. |
| Claim and row | [Criteria, calibrated readings, affected preparations and open clauses](PR.md) |
| Evidence | Scientific revision `231328679688bf44245ea33c9bbb2c4f2a4cca82`; all package checksums in [SHA256SUMS](SHA256SUMS). |
| Nominated law | M10 Interval Echo `09f062f77f7f540f2783f128ae6314c5d8b818ea`; no repin proposed. |
| Simulator and guide | [Row 27 observer guide](https://floatingpragma.ai/experiments/reciprocal-seam-row-27.html). Diagrams illustrate the comparison; the simulation source is pinned in [SOURCE.md](SOURCE.md). |
| Proposed text | [PR.md](PR.md). Its digest is listed in SHA256SUMS. Destination OpenWave M10. Outgoing base/head open. |
| Participants | Historical RER producer, Codex package reviewer, independent Codex scientific reviewer, RER integrator and owner. |
| Audit and scope | [AUDIT.md](AUDIT.md) and [DESIGN.md](DESIGN.md). |

### A. The claim meets the actual criterion

For a theorem-backed claim, trace each published clause to the conclusion it requires. Record which hypothesis the experiment discharges and what establishes the other hypotheses. Credit a complete chain and identify the first unsupported implication of an incomplete one.

- [x] **A1. Terms read together.** The exact row clauses, the M10 admission terms and every applicable maintainer
  decision are cited with their versions. "Static" and another column's precedent do not waive the own-process
  rule.

  **PASS.** Official clause, original scorecard and M10 admission are pinned in PR.md and SOURCE.md.

- [x] **A2. Evidence per clause.** Each claimed clause has an evidence-linked assessment: full, weaker, absent or
  negative. The requested mark follows that assessment, and for approval every criterion clause warrants full
  credit. The record says which properties follow from the process and lists every supplied ingredient. A weaker or
  absent clause leaves the row on HOLD.

  **PASS.** PR.md assesses the observed clause and the missing native implication with the actual numbers.

- [x] **A3. Law contribution established.** For each claimed property, the record states what the dynamics
  contributes and shows that the headline is not guaranteed by the alphabet, preparation, geometry, calibration or
  decoder. Native execution alone does not satisfy this item.

  **PASS.** DESIGN.md and PR.md identify supplied radial coupling, probes and exterior.

- [x] **A4. Operational interpretation supported.** The chain from the process to observer records, observable and
  physical interpretation is explicit and checked. Hidden simulator state is confined to labelled audits. Calling a
  quantity charge, energy or spin is supported by the claimed tests. A reference signal is coupled to the actual
  source or its retained measured outcome; source-independent calibration alone is insufficient. Where a compiler
  consumes a derived source operator or coefficient, both its derivation and its faithful implementation are
  checked, and reading back the programmed value counts as no independent physical test.

  **PASS.** Local emissions, endpoints, ticks, enrolled sources and equations are stated in PR.md.

- [x] **A5. Existing work and limits retained.** Relevant established results, theorem hypotheses, prior failures
  and dependencies are read and cited. Neither positive nor negative conclusions exceed the tested domain. The search
  of this repository and of earlier studies for the same question is recorded with paths and commit, and every
  quotation was checked at its source.

  **PASS.** SOURCE.md pins the producer and historical records. AUDIT.md retains the scope and prior knowledge.

- [ ] **A6. Every outcome-deciding choice is forced or independent.** For each line of the section 3 ledger,
  check the control or proof. Where the row turns on the choice, cite the passage that fixed it. For a selection
  rule, trace its inputs, constraints and tie-breaks to their sources and check what they actually fix. Record
  `FAIL` for a deciding choice selected for the target. Record `OPEN` if dependence is unresolved or the origin
  of a deciding choice is unknown. Either finding puts the full-credit request on HOLD.

  **FAIL.** The shared spherical clock and light action was supplied; the tested data do not select it on the nominated law.

- [x] **A7. The object and the property are named.** For a composite or prepared object, each part and each piece of
  the preparation was removed in turn, and the record says which the result needs. The claim names the smallest
  object and the exact property. No question whose answer decides the mark is left to the reviewers.


  **PASS.** DESIGN.md defines the counted ordinary and held sources, comparator and instrument.

### B. The headline can fail for the right reason

- [x] **B1. Falsifying outcome specified for every claim.** The record answers **"What possible run outcome would
  falsify each claim?"** Before the claimed run, it records for each scientific claim the counterexample or outcome
  representable in the test domain, the measured quantity and detector, and the exact rejection condition or
  statistical threshold, with evidence that the detector can register the relevant effect. Proof counterexamples,
  statistical rejection and inconclusive timeouts are distinguished. A corrupted-input failure or a gate guaranteed
  to pass by construction does not fulfil this item for a claim of dynamical emergence.

  **PASS.** The falsifiers in DESIGN.md are implemented on the recorded arms in headline.py and audit.py.

- [x] **B2. Relevant alternative law tested.** The same observer and readout test an appropriate changed law on the
  claimed object. The result separates the target property from the competing law, with the relevant geometry and
  symmetry preserved. A changed magnitude alone does not establish a return-period claim.

  **PASS.** The documented changed-law control runs on the matched inner readings or corresponding local clocks. See AUDIT.md.

- [x] **B3. Detector and identities audited.** Planted effects are detected; integrity mutations and identities are
  listed separately. An impossible half charge, a planted phase or a corrupted file receives no emergence credit.
  Aliased readings are resolved without inserting the claimed answer.

  **PASS.** Independent tampering checks and detector results appear in AUDIT.md and AUDIT_RECEIPT.json.

- [x] **B4. Coherence dependence stated.** Each claim says whether it uses classical branch statistics, coherent
  amplitudes or a conditional reconstruction, with the supporting calculation or control. Coherence is never
  credited because another component of the package uses it.

  **PASS.** These are classical deterministic trajectories of the declared spherical-dust instruments. No coherent or interference effect is claimed.

- [x] **B5. Records of a run.** A claim about what observers read is shown on the records of single runs, and a mean
  over runs is labelled as a mean. Where the two differ, as for integer currents against a mean field, the claim
  states which one it uses. A claimed force names the event that reads the records and the control that scrambles
  them.

  **PASS.** Raw integer time, position or bearing tickets appear for individual simulated runs under data/.

- [x] **B6. Controls change the claimed property.** Every filed control was run. Each changed-law control gives
  another answer on the property as claimed; a control that returns the same headline is reported as such and the
  claim is narrowed to the part that changes. The observable is reported beyond the claimed window, and each
  property that one reading combines is reported.


  **PASS.** With radial clocks preserved, altered angular light transport changes both recorded angles and return times.

### C. Calibration and the review objections are resolved at the claimed scope

- [x] **C1. Inputs do not validate themselves.** All measured constants, fitted choices, scales and selection
  decisions are listed. Every calibrated claim identifies the independent test left after fitting and reports its
  outcome, misses included. Clocks, units and composition conventions agree. Conditional acceptance and the complete
  implementation error are propagated into the reported interval of the observable; floating-point residuals do not
  replace that interval.

  **PASS.** The ordinary-only gain is disclosed. Held discrimination is reproduced independently. An absolute derived G is outside this claim.

- [x] **C2. Row 1, if claimed.** The evidence follows a route the review supports to law-selected units or a genuine
  configuration invariant. Supplied integrality and equivalent load-vector topology earn no quantization credit.
  Density and background limits are explicit, and known counterexamples are kept.

  **N/A.** No OW-01 charge claim.

- [x] **C3. Row 2, if claimed.** State selection is attributable to the dynamics beyond the preparer's choice, with
  holding or return demonstrated. The anchored energy passes either separated-copy additivity or an unanchored
  prediction compared with measurement. Lower modes and any separated-pair excess have evidence-linked dispositions.
  A transfer eigenray or an additive record cost alone is insufficient.

  **N/A.** No OW-02 electron claim.

- [x] **C4. Row 7, if claimed.** The evidence defeats the symmetry-preserving alternative. The supported route is
  either dynamical antipodal identification that retains directional information, or a full-turn sign and two-turn
  return measured by interference with finer turns. Even readers, vacuum erasure and planted phases are excluded as
  explanations of the claimed success.

  **N/A.** No OW-07 spin claim.

- [x] **C5. Review questions answered.** Every applicable prior criticism has a disposition and evidence. A
  follow-up to the M10.2 review answers its three questions: possible falsifiers, actual coherence dependence, and
  the separated-pair excess. A follow-up to the M10.3 or M10.4 review answers theirs: what fixed the piece the
  outcome turns on, which property the row claims, and what the object needs. Any remaining issue lies outside the
  requested claim and is explicitly scoped; a blocker is never relabelled as a caveat to obtain partial credit.

  **PASS.** AUDIT.md treats the force of each alternative and each supplied piece; native claims remain open.

- [x] **C6. Space, if claimed.** Three directions and a distance rest on the candidate's position record and its
  far-field reading, with the limits of the rank-three theorem stated. A count of cells, a growth exponent, a
  spectral dimension or a declared three-dimensional routing earns no credit for dimension.

  **N/A.** The candidate supplies spherical area radii. This package claims no emergence of three spatial dimensions.

- [x] **C7. Row 4, if claimed.** The piece the persistence turns on passes A6, on the route the standing decision
  names. The claim states binding or persistence and the object it holds for. Each addressed operation of the
  preparation and the detector is checked as an operation of the law or is named as outside the claim. The record of
  every choice matches what the review found for the ✅ cell of another column: logged with its reason before the
  run, with no selection for persistence.


  **N/A.** No OW-04 persistence claim.

### D. One candidate and a traceable experiment

- [x] **D1. Complete candidate bound.** Law, state, preparation, scheduler, controller, memory, read and reset
  operations, decoder and outcome alphabet are specified, and changed protocols are registered as new candidates
  with ancestry. The schedule is stated as a partial order of events or as local clocks, every schedule-dependent
  number of the claim was computed under it, and any dependence on a count of the events of the whole carrier is
  stated.

  **PASS.** SOURCE.md binds the candidate implementation, ordinary/held preparation, clock action, producer, input versions and intervals.

- [x] **D2. No borrowed successes.** All claimed clauses run on the same candidate, with any common-source join
  implemented and tested. The source commit is retrievable and preserved, and a different tree of the main branch
  cannot replace it. Any pin proposal has the owner's recorded decision. A whole-object claim checks the joint state
  and observable, including correlations and one common physical transformation; matching marginals or separate
  relabelings are insufficient. Removed preparation assumptions do not reappear in the observer's references, inputs
  or controller. Random seeds, lookup tables, file names and run order leak no hidden input label into a reader
  described as blind or record-only.

  **PASS.** PR.md limits all positive tests to the same dust construction. The current M10 and Reciprocal Seam candidates are identified separately.

- [ ] **D3. Timing is genuine.** Design, code, inputs, seeds, controls and numeric gates were frozen before the
  claimed confirmatory run, with pushed-history evidence and the applicable upstream task registration. Earlier
  pilots and discoveries are disclosed. Historical reproduction is labelled as such and never backdated into a
  prospective test; amendments preserve the original record.

  **OPEN.** Historical controls and predictions were known. A preregistered new claim on the nominated candidate has no verified prospective commit.

- [x] **D4. Execution matches the claim.** Receipts bind the frozen source and inputs. Literal native calls,
  enumeration, matrix powers and sampled histories are distinguished, and any compression has a checked equivalence
  argument.

  **PASS.** The source acquisition ran separately. headline.py uses only its published tickets and declared calibrations.

- [x] **D5. Full outcomes retained.** Failures, timeouts, invalid and complement outcomes and failed alternatives stay
  available. Statistical claims state uncertainty, selection and power; finite samples establish no universal claim
  without the required proof. Composed instruments retain upstream as well as terminal failures. Numerical comparison
  centres and trace drift are distinguished from positive physical outcome laws, with gain and conditioning bounds
  where required.

  **PASS.** All declared blank, ordinary, held and altered arms for these fixed protocols remain in the raw files, including failed alternatives.

- [ ] **D6. A returning row resolves the recorded objection.** Cite the decision, the route taken and the
  evidence that meets the stated objection. For a choice that held the mark, show what fixes it independently
  or what removes the dependence. Give the A6 finding for each replacement. Where one setting can mask another,
  give the matched comparison across both. An unresolved replacement keeps the row on HOLD.


  **OPEN.** No new test overcoming the coupled-mechanism objection on the nominated carrier has been established.

### E. A reviewer can inspect and reproduce the submitted evidence

- [x] **E1. Small offline check.** A reviewer can read the complete primary execution path and its bounded inputs.
  The headline reproduces in under 60 seconds, with command, environment, runtime and exit status recorded. A
  download-and-execute wrapper does not satisfy this item. Failed scientific gates produce a nonzero exit, verified
  by mutations of the actual checks. Verification preserves saved evidence, and an explicit first-record mode is
  distinguished from read-only replay.

  **PASS.** Both bounded standard-library entry points work from an isolated copy. Data mutations are reported in AUDIT.md.

- [ ] **E2. Clean replay and custody.** A clean copy of the submitted commit reproduces the reported results, and
  manifest verification passes. Portability accommodations and provenance limitations are explicit and reviewed.

  **OPEN.** A clean bounded replay and checksum checks are possible from this package. Verification of an outgoing OpenWave source commit awaits release.

- [x] **E3. Scientific adversarial review.** For each scientific claim, Codex attempts to refute the interpretation,
  reproduces or independently checks the headline, and tests a relevant competing law or counterexample. The record
  holds its verdict, the evidence and the producer components the audit used.

  **PASS.** AUDIT.md records the independent calculations, second reviewer and the competing-law and adverse record tests.

- [ ] **E4. Mandatory Codex audit.** Codex records a verdict on the exact outgoing version of every submission. The
  audit binds the applicable candidates and manifests, the claim wording, the attachments, the diff and the
  pull-request text. An award request also records the complete G6 audit and the applicable G0 to G8 confirmations.
  A second Codex worker within the project can perform the independent audit. Each blocking finding is resolved and
  its retest recorded.

  **OPEN.** Local evidence received a scoped review. A full-credit audit must include an actual outgoing diff.

- [ ] **E5. Repository checks pass.** The packet files, manifests, the candidate's `EVALUATION.json`, its entry in
  [openwave_criteria.json](https://github.com/FloatingPragma/observer-patch-holography/blob/231328679688bf44245ea33c9bbb2c4f2a4cca82/model/evaluation/openwave_criteria.json) and the review records agree. The packet's
  replay and tests pass, and these checks pass from the repository root, with their output attached:

  ```sh
  python -m model evaluate --check
  python tools/check_private_links.py
  python tools/check_docs_policy.py
  python -B -m pytest -q model/candidate_laws/<law>/openwave
  ```

  Submission-related violations are resolved; unrelated workspace diagnostics are identified separately. A clean
  checker replaces none of the scientific checks above. G9 waits for the actual upstream decision.

  **OPEN.** Both Lean steps and 78 focused original tests passed. The candidate evaluation, private-link and documentation policy checks passed. The full outgoing CI and OpenWave source await a release. See AUDIT.md.

- [x] **E6. The replay is the authors' own route.** The filed replay builds its operators from the pinned data and
  the equations of the method note and imports no reviewer script. The independence statement lists every imported
  module. Each step from the pinned law to the computed model has a small exact check or is named as outside the
  claim.


  **PASS.** headline.py uses only the standard library and the committed historical data. It imports no package auditor. README.md gives the separate full acquisition.

### F. Final submission and release

- [x] **F1. Text matches the evidence.** Task, method note, receipt, proposed cell and pull-request description agree
  on candidate, result, supplied ingredients, limitations and requested mark. The cell meets the 65-word limit.
  Official decisions are attributed to the maintainers. The simulator URL was opened and the view, law and
  observable named for each row were verified. Any claimed continuum limit carries its derivation and hypotheses.
  Remaining criteria and anticipated acceptance are identified as research goals. Counts drawn from a computed law
  are labelled as draws, and the probability carries the claim. Every number word, dimension and name agrees with
  the specification, and the method note carries its `**Scope**:` line.

  **PASS.** PR.md, DESIGN.md, the receipts and the bounded local score all state the same narrow outcome.

- [ ] **F2. Outgoing diff and source reviewed.** The final OpenWave diff, pull-request text, paths, existing links
  and contribution requirements are checked against the intended base. The source files at the commit of this
  repository named in the pull request match the bound manifest, trace to the candidate, and pass the documented
  checks from a clean copy using only reviewer-accessible inputs and dependencies. The planned source link names
  that commit. Concurrent work is preserved.

  **OPEN.** There is no outbound OpenWave branch or diff. Only the review materials are prepared.

- [ ] **F3. Completed audit record signed.** The Codex auditor records the disposition of A1 through F2, with
  evidence for every applicable check and a reason for each `N/A`. All applicable checks through F2 pass. Producer and
  auditor identify the exact reviewed packet and outgoing diff, and the completed checklist is included or linked in
  the draft.

  **OPEN.** This scoped Codex audit records HOLD. A signed full-credit release audit awaits a qualifying result and an exact outgoing version.

- [ ] **F4. Owner authorization covers this version.** The owner's final authorization for the audited version and
  the actions it covers are recorded: pushing the source commit if it is unpublished, and opening the OpenWave pull
  request in the same release. The public commit is verified anonymously against the audited manifest before the
  pull request opens, and both immutable links are recorded after filing.


  **OPEN.** The owner requested package preparation and RER publication. No upstream filing was authorized.

### Completion record

**Codex row and exact package verdict: HOLD.** The retrospective construction warrants the scoped evidence recorded above. E2, E4 and the final release checks remain open. No released OpenWave diff, filed PR or new maintainer decision exists for this package. The owner retains the filing step. [Audit](AUDIT.md) · [Replay](README.md)

## Later optical result on a separate candidate

**HOLD.** The 12 December [image test](https://github.com/FloatingPragma/observer-patch-holography/blob/c0a15d7b1e0f872d296787d1c13f349dec2b6fc8/model/candidate_laws/reciprocal_seam/openwave/row_27/pentagon_light/free_images/AUDIT.md) changes only the local Reciprocal Seam assessment to Partial. Reproduce the bounded result with `python3 -B optical_check.py` and verify the included counters against SHA256SUMS. This result shares no source calibration with the dust experiment. The earlier checklist applies to the dust packet. The Reciprocal Seam outgoing diff, complete timing clause, repin and filing remain pending.
