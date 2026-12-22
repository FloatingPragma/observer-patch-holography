# Three Mamenas–Visser OpenWave submissions in preparation

**Row 9 establishes a neutral decay emission. Row 22 finds zero excess static energy for the tested colour pins. Row 30 establishes the finite matter-wave relation for a coherent excitation carried through native ports on a prepared guide.** All three full-credit filings are on hold. The M10 column still scores Interval Echo. The proposed replacement and its three research tasks are local drafts. [OpenWave criteria and comparison cells](AUTHORITY.json) · [Submission checklist](CHECKLIST.md) · [Proposed candidate](../../release/PIN.md)

| Row | What two observers can compare | What the finite inference still needs for a full mark |
| --- | --- | --- |
| 9 · Neutral decay product | One monitored donor loses one rung to a fresh collector. The complete outlet has survival probability 2⁻ⁿ after n offers. Two charge readouts on the released product bound its excess below 0.00001491 calibrated units at simultaneous 99% confidence. | A sufficiently small intrinsic inertial mass for the **same** emitted product. A flight reader admits that specimen, but the calibrated frequencies depend on the guide and its filters exchange energy with the specimen. [Decay](../../row_09/physical_decay/SUBMISSION.md) · [Same-product flight and calorimetry](../../row_09/emission_flight/README.md) |
| 22 · Colour confinement | The marker carries a conserved current. At every tested separation, the passive two-pin energy equals the sum for two single pins. The 320-cell result covers 7,360,800 nonadjacent pairs through the finite locality argument. Prepared hot material releases its heat at fixed separation. | An unscreened native colour source whose relaxed material must store a positive work per crossed link, and a physical energy/length calibration for those links. A supplied positive-cost flux register verifies the finite cut implication. [Static comparison and positive control](../../row_22/native_separation/METHOD_NOTE.md) |
| 30 · Matter waves | On three native port circuits, all 22 moving laboratory comparisons agree with the finite phase shell and its predicted continuum-error bound. Seventeen resolve the finite-spacing correction. The bypass and nonrelativistic comparison each miss all 22. | A freely propagating matter mode with a rest clock, rod and service rule selected independently of the target. The directional filters, timing and ring define the present guide. [Native circuit and proof](../../row_30/native_record/README.md) · [Independent reconstruction](../../row_30/native_record/CROSS_REVIEW.md) |

These are experiments in the finite model. The code computes the physical instrument's outcome probabilities. The archived draws simulate what each laboratory would record. Every comparison uses the original cohort, including admissions, losses and timeouts. The positive findings and their calibration assumptions are attached to each individual source. [Alternative theorem routes](ALTERNATE_ROUTES.md) · [Choice and proof record](DECISIONS.md)

## Local handoff

The [maintainer cover](PR_DRAFT.md) accompanies an [OpenWave research patch](upstream.patch) based on the prior local M10.5 nomination. It proposes M10.6, M10.7 and M10.8 as backlog tasks, with two small executable demonstrations. The patch changes six research paths and requests no model-table change. [Patch verification](PATCH_REVIEW.md) · [Task 9](tasks/m10_6_task_details.md) · [Task 22](tasks/m10_7_task_details.md) · [Task 30](tasks/m10_8_task_details.md)

The full reviewed source is identified by the local tag `mamenas-visser-openwave-09-22-30-20261129`. A portable Git bundle and its SHA-256 sidecar accompany this directory in the shared checkout. The bundle contains the complete local source history since public OPH commit `6bf94c39e82f255cdcab6e01a8593a3ba70c69d3`. Its source tree includes the three generated evaluation reports, and their exact integration diff is preserved here. Earlier rows and the original custody of their evidence are documented by the parent snapshot. [Verification and transfer](VERIFICATION.md) · [Generated evaluation diff](GENERATED_SCORECARD.patch)

From the repository root, run the dossier verifier with the project's Python environment. Its default replays the scientific measurements and standalone headline checks. The repository checks also validate the isolated tag's evaluated scorecard, project checks and Lean theorems. See the verification report for the exact environment.

~~~sh
packet=model/candidate_laws/mamenas_visser/openwave/submission_preparation/rows_09_22_30
.venv/bin/python -B "$packet/replay.py" --hashes-only
.venv/bin/python -B "$packet/replay.py" --repo-checks
~~~
