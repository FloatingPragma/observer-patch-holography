# Row 1 · Submission checklist

**Local grade Partial. Filing verdict HOLD.** No mark is requested. The evidence supports a partial mark (⚠️) at the stated scope. This is the checklist of [section 10 of the submission guidelines](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#10-mandatory-submission-checklist), completed by the producer of the package on 8 December 2026 (UTC+7). A producer's completion is no independent audit. No auditor has recorded a verdict on this version.

**Why HOLD.** Every clause of the official criterion is met in part ([CLAUSES.md](CLAUSES.md)). The integer unit is read through the declared charge table, and its zero per unit of load ($t=0$) is supplied by that table and the comparator calibration. The field of the declared construction carries no compact seam character, so a native topological charge is not shown. Three lines of the [choice ledger](PREMISES.md#choice-ledger) read OPEN: the electric seam rule, the zero of charge per unit of load and the selection of the two births. G6, the audit of the exact outgoing version, and F4, the owner's authorization, are OPEN.

**What would clear it.** An absolute current across unequal loads, read against a reference fixed independently of the charge table, which fixes $t$ (`cross_load_agreement_forces_zero`). A compact seam character or an equivalent native topological selector coupled to the same records, computed where fractional alternatives are representable. A requirement dated before the row's work that fixes the electric seam rule, and a frozen rule that selects the births. Then a confirmatory run registered before its outcome, a clean replay from a commit that carries the package, an independent audit of the exact outgoing version and the owner's authorization.

## Identify the submission

| Field | Required entry | Entry for this package |
| --- | --- | --- |
| Requested decisions | Full credit (✅) on one row's complete official criterion, plus any accompanying pin change. | None while the row is on HOLD. The evidence supports ⚠️ at the stated scope ([PR.md](PR.md), [CELL.md](CELL.md)). A filing on Reciprocal Seam carries a pin move, which is the owner's decision and is open ([PIN.md](PIN.md)). |
| Rows and claims | The literal criterion, the dated upstream mark, the precise claim, the requested mark, the supplied inputs and the open clauses of each row. | Row 1, OW-01: "Exhibit an integer topological electric charge and exclude division of one unit between two half-charged excitations." ([criterion](../../model/evaluation/openwave_criteria.json), upstream source pinned at `d4fc3e40` in [DESIGN.md](DESIGN.md)). Upstream mark 🚧 on the Interval Echo pin at OpenWave `a592cc61` ([acceptance review](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/README.md)). Claim: disjoint rim observers read $(-1,0)$ or $(0,-1)$ e at ½ each, cross moment 0, on ranks 49 and 5 of release `20261203-electric-seams-v1`, and resolve two sharp halves, cross moment ¼, on the half-current control. Requested mark: none. Supplied inputs: electric seam rule, charge table, three colour references, balanced field, vacant spectators, booked route ([DESIGN.md](DESIGN.md)). Open: zero of charge per unit of load, native topological attachment ([CLAUSES.md](CLAUSES.md)). |
| Law and evidence | The pin, the proposed immutable pin if any, the reason for the correction, the packet paths and the manifest hashes. | Official pin: Interval Echo `09f062f77f7f540f2783f128ae6314c5d8b818ea`. Candidate of the package: Reciprocal Seam; no immutable pin is proposed in this package ([draft repin](../PR_Repin_Reciprocal_Seam/PR.md), owner's decision, open). Packet: `openwave/1/`, hashed in [MANIFEST.sha256](MANIFEST.sha256) and [SHA256SUMS](SHA256SUMS); research files hashed in [PIN.md](PIN.md#research-files-the-package-rests-on). |
| Public source of a row filing | The commit of this repository that carries the sources, the row's directory under `openwave/`, the manifest of the exact publication files, and the commands that reproduce the row from a clean copy of that commit. | Research records at `8c75dd3273f23d10492b805878f27eda9b87b2d2`. No commit carries this version of the package yet. Directory `openwave/1/`; manifest [MANIFEST.sha256](MANIFEST.sha256). Commands from the repository root: `python3 -I -B openwave/1/headline.py` and `shasum -a 256 -c openwave/1/MANIFEST.sha256`. |
| Simulator | The public URL, the mode or view, the implementation and the observable it demonstrates for each row. | [Large Defect Collider, row 1](https://ldc.floatingpragma.ai/?experiment=row-1). The page loads (HTTP 200). Its row-1 view, law and observable were not inspected for this package. The row's numbers come from the Python implementation `model/candidate_laws/reciprocal_seam/electric.py` ([PIN.md](PIN.md)). |
| Outgoing version | Destination, base and head or exact diff hash, path and hash of the pull-request text, and attachment digests. | Destination `openwave-labs/openwave`. Base and head not fixed; no outgoing diff exists. Pull-request text [PR.md](PR.md), SHA-256 `e55d70e692b87f33a170c4f408d68dcedd5eaa2a647032476cc1aaf706a0866b`. Attachment digests: [MANIFEST.sha256](MANIFEST.sha256). |
| Participants | Producer, Codex auditor, integrator and owner. | Producer: the preparation of 8 December 2026. Auditor: not assigned. Integrator: not assigned. Owner: the repository owner, who files. |
| Review record | Date, time zone, audit path and the completed checklist. | 8 December 2026, UTC+7. No audit path. This checklist. |

## Status of every item

| Item | Status | Evidence and observed result |
| --- | --- | --- |
| A1 | OPEN | The row clause is cited from its upstream source at `d4fc3e40` ([DESIGN.md](DESIGN.md)), the mark at `a592cc61` and the M10.2 decision at `bab6818b` ([PR.md](PR.md), [PREMISES.md](PREMISES.md#answers-to-the-m102-review-of-row-1)). The own-process clause has its own line ([CLAUSES.md](CLAUSES.md)). The M10 admission terms are cited only through [section 3 of the guidelines](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#3-the-platforms-bar); the package gives no version of them. |
| A2 | OPEN | Each clause has an evidence-linked assessment, and every clause is met in part ([CLAUSES.md](CLAUSES.md)). The requested mark follows: none, with ⚠️ supported. Supplied ingredients are listed in [DESIGN.md](DESIGN.md) and [PREMISES.md](PREMISES.md). No clause warrants full credit. |
| A3 | OPEN | The dynamics contributes the gain: only gain one keeps every owner's comparison $G=DE-\rho$ (`all_owners_preserved_iff`, [data/gain-sweep-rer.json](data/gain-sweep-rer.json)). The integer of the headline follows from the declared charge table: pure hypercharge on the same history gives $(-1/2,-1/2)$ and $t=3/2$ gives $(1/2,-1/2)$ or its reverse ([data/topology-closeout.json](data/topology-closeout.json)). |
| A4 | OPEN | The chain from the strict write and the booked exchanges to the rim observers' sums and the joint law is explicit and checked by exact enumeration and the cited Lean declarations ([METHOD_NOTE.md](METHOD_NOTE.md)). The archive supplies addresses, enrollment and the archived strict outcome; the preparation, route and rim readings are fresh exact replays ([RECEIPT.json](RECEIPT.json)). The absolute unit of the charge reading is the declared table; no reference fixed independently of the table is coupled to the source. |
| A5 | PASS | Prior work with commits, the M10.2 review, the flagship paper (lines 1782 to 1785 and 1794 to 1796) and the gauge paper (line 941) are cited and the quotations were checked at their source ([DESIGN.md](DESIGN.md), [PREMISES.md](PREMISES.md)). Limits are kept: driven terminal operations and 35 other births are outside the result ([METHOD_NOTE.md](METHOD_NOTE.md#what-was-not-computed)). |
| A6 | OPEN | Three ledger lines read OPEN: the electric seam rule (commit `161baf823`, 3 December 2026, during the row's work), the zero of charge per unit of load, and the selection of ranks 49 and 5 with no recorded rule. The gain, isospin weight, neutral reference, Gauss calibration and exterior $+e$ are forced ([PREMISES.md](PREMISES.md#choice-ledger)). |
| A7 | OPEN | The object is one weak lower stock left by the strict write; the property is that two disjoint rims cannot each hold part of it (`disjoint_cuts_one_marker`). Disconnecting the seam coupling gives $(0,0,0)$. Placements, spectators and the route rule were varied on the Level 1 sphere only; on Level 202 they are not varied ([PREMISES.md](PREMISES.md#choice-ledger)). |
| B1 | OPEN | Falsifier: a positive-weight outcome with both rims nonzero, or $c\neq0$ ([DESIGN.md](DESIGN.md), [CONTROLS.md](CONTROLS.md)). The detector registers halves (half-current control). Every result is retrospective. With the declared table no run on this preparation can return the falsifier, so the gate passes by construction of the table. |
| B2 | PASS | The same readers on the same history: pure hypercharge gives $(-1/2,-1/2)$, cross moment ¼; $t=3/2$ gives $(1/2,-1/2)$ or its reverse, cross moment $-1/4$ ([data/topology-closeout.json](data/topology-closeout.json)). Gain ½ on the Level 1 sphere gives two sharp halves on half the branches ([data/gain-sweep-rer.json](data/gain-sweep-rer.json)). `headline.py` rechecks all three. |
| B3 | PASS | Planted half current: detected as $(-1/2,-1/2)$, cross moment ¼, Gauss residuals $-1/2$ and $+1/2$. Integrity mutations (three in-memory, three on scratch copies) and identities are listed separately in [CONTROLS.md](CONTROLS.md) and [RECEIPT.json](RECEIPT.json). The half-current control earns no credit ([PREMISES.md](PREMISES.md#choice-ledger)). |
| B4 | PASS | The joint law uses the sharp outcomes of the strict write with exact branch weights ½. The paired-herald argument also covers coherent sums of supported branches ([PREMISES.md](PREMISES.md#answers-to-the-m102-review-of-row-1)). |
| B5 | PASS | Each branch is one history read by both rim observers; the weights ½ are computed branch weights of exact enumeration, and the moments are labelled as moments of that law ([RECEIPT.json](RECEIPT.json), [METHOD_NOTE.md](METHOD_NOTE.md)). No force is claimed. |
| B6 | PASS | Every filed control was run. Half current, gain ½, $Q=Y$ and $t=3/2$ change the joint reading. Gains 0 and 2 return whole units; this is reported and the claim is narrowed to the owners' Gauss comparison, which separates them from gain one ([CONTROLS.md](CONTROLS.md)). Readings after 0, 1 and 3 face updates; face steps preserve every rim sum by `preserves_budget`. |
| C1 | OPEN | Inputs and choices are listed ([PREMISES.md](PREMISES.md)). The isospin weight has an independent test: colour levels read 0.363, 0.353 and 0.333 of the weak unit, which gives $\alpha=1$ ([gauge paper line 1145](../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1145)). The zero of charge per unit of load has no independent test. |
| C2 | OPEN | The integer is carried by the declared charge table at gain one; supplied integrality earns no quantization credit. Density and background limits are stated in the [scope line](METHOD_NOTE.md#results-beside-their-gates). Known counterexamples are kept: $Q=Y$, $t=3/2$, gain ½, and `topology_and_gauss_allow_half_split`. |
| C3 | N/A | No row 2 claim. |
| C4 | N/A | No row 7 claim. |
| C5 | OPEN | The three M10.2 questions are answered ([PREMISES.md](PREMISES.md#answers-to-the-m102-review-of-row-1)). The review's reason, integer by definition of the carrier, is answered in part: half units are representable and resolved, and the integer is still carried by the declared table. |
| C6 | N/A | No claim of space or dimension. The 590 spatial periods are charge readings on the camera. |
| C7 | N/A | No row 4 claim. |
| D1 | OPEN | Law, preparation, reader, decoder and outcome alphabet are stated ([METHOD_NOTE.md](METHOD_NOTE.md), [DESIGN.md](DESIGN.md)). The booked route is a sequence of full exchanges followed by declared face steps. The package does not state the schedule as a partial order of events or as local clocks. |
| D2 | OPEN | All clauses are on Reciprocal Seam. Research records are at `8c75dd32`. The pin move has no recorded owner decision ([PIN.md](PIN.md)). |
| D3 | OPEN | Every result is retrospective and known ([DESIGN.md](DESIGN.md), [TASK_DRAFT.md](TASK_DRAFT.md)). No registration or upstream task precedes a confirmatory run. [PREREG_DRAFT.json](PREREG_DRAFT.json) is unfiled. |
| D4 | OPEN | The research receipt binds its input camera by SHA-256 `de1d0a63…` and stores summaries only; it binds no source hash. The source files are hashed in [PIN.md](PIN.md). [RECEIPT.json](RECEIPT.json) states that the rim readings are an exact enumeration of the four heralds through the registered operations, with no sampled draws. |
| D5 | PASS | All four heralds at both births, both outcomes and the controls are kept. Universal statements rest on the cited proofs. No statistical sample is claimed. The 35 other births are named as outside the result. |
| D6 | OPEN | The M10.2 objection is answered in part ([PREMISES.md](PREMISES.md#answers-to-the-m102-review-of-row-1)). The piece that replaces the integer carrier, the declared table, has its A6 line OPEN. |
| E1 | PASS | `python3 -I -B openwave/1/headline.py` from the repository root: exit 0 in 0.073 s, Python 3.13.0, standard library only ([RECEIPT.json](RECEIPT.json)). Three in-memory negative controls are rejected with their reasons. Changed data values in scratch copies exit 1. Verification is read-only. Some headline numbers are read back from stored summaries, as [METHOD_NOTE.md](METHOD_NOTE.md) states. |
| E2 | OPEN | Manifest verification passes in this worktree. No commit carries the package, so no clean-copy replay is recorded. |
| E3 | OPEN | No independent adversarial review of this package exists. |
| E4 | OPEN | No audit binds an exact outgoing version. |
| E5 | OPEN | Run from the repository root on 8 December 2026 with the repository's virtual environment: `python -m model evaluate --check` exit 1 on that day, on an evidence path of the row 4 package that had moved; it exits 0 in the commit that adds this package. `python tools/check_private_links.py` exit 0, "private links: 0 file(s)". `python tools/check_docs_policy.py` exit 0. `python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_01` exit 0, 25 passed. The full `model/candidate_laws/reciprocal_seam/openwave` suite reached the two-minute limit with no failure reported and is not complete. The OW-01 status and note in `EVALUATION.json` and `openwave_criteria.json` agree with this package (partial). |
| E6 | PASS | [headline.py](headline.py) imports collections, copy, fractions, json and pathlib only, reads [data/](data/) and the equations of the method note, and imports no research or reviewer code. The steps from the law to the computed model rest on the cited Lean declarations; the Lean modules were not rechecked for this package ([RECEIPT.json](RECEIPT.json)). |
| F1 | OPEN | Task, method note, receipt, cell and PR text agree on candidate, result, supplied pieces, limits and the absence of a requested mark. The cell has 65 words. The method note carries its `**Scope**:` line. The simulator page loads; its view, law and observable were not verified. |
| F2 | OPEN | No outgoing OpenWave diff and no source commit carrying the package exist. |
| F3 | OPEN | No auditor has recorded the disposition of A1 to F2. |
| F4 | OPEN | No owner authorization is recorded for this version. |

## Filing gates

| Gate | Disposition |
| --- | --- |
| G0 | Design, observers, supplied inputs and prior knowledge are recorded ([DESIGN.md](DESIGN.md)). |
| G1 | OPEN. Unfiled drafts only ([TASK_DRAFT.md](TASK_DRAFT.md), [PREREG_DRAFT.json](PREREG_DRAFT.json)); every result is known. |
| G2 | Retrospective reproduction recorded ([RECEIPT.json](RECEIPT.json)). |
| G3 | Controls recorded ([CONTROLS.md](CONTROLS.md)). |
| G4 | Offline replay and manifest ([headline.py](headline.py), [MANIFEST.sha256](MANIFEST.sha256)). |
| G5 | Method note and proposed cell ([METHOD_NOTE.md](METHOD_NOTE.md), [CELL.md](CELL.md)). |
| G6 | OPEN. No audit of the exact outgoing version. |
| G7 | OPEN. The pin move is the owner's decision ([PIN.md](PIN.md)). |
| G8 | OPEN. Every clause is met in part ([CLAUSES.md](CLAUSES.md)). |
| G9 | OPEN. Nothing is filed. |

## Completion record

| Decision | Record |
| --- | --- |
| Mandatory Codex audit | Not performed. |
| Final diff review | Not performed; no outgoing diff exists. |
| Codex row verdict | Not recorded. Producer's standing: **HOLD**, blocker A6, C2 and the native topological attachment. |
| Codex package verdict | Not recorded. |
| Owner release (F4) | Pending. |
| Sending status | Not ready to send. |
| Filed row | None. |

## Requirement text

Copied from section 10 of the [submission guidelines](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#10-mandatory-submission-checklist). The boxes stay unchecked; the status table above is the assessment. The one link is adjusted to this folder.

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
