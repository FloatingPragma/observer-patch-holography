# Reproducing the measured-source submissions

The proposed Mamenas–Visser law is the single public source commit `2ce7905b302b3aa413e95aabb8b6e3c838082e41`. The new offline scientific tag is `mamenas-visser-openwave-09-22-30-measured-20261129`. It builds directly on the previous three-row research commit `8d1df138756d47900d6cc66e2c1111ff4b66c3f2`. The source tag includes the actual relative-frequency, impulse, colour and sector-fringe experiments, the earlier calibrations and signed dependencies needed to rerun them, the three targeted integrated assessments and this submission dossier. The proposed public-platform amendment is a separate staged diff. [Authority](AUTHORITY.json) · [Scientific dependencies and primary checksums](SCIENCE.sha256) · [Historical prerequisite](../rows_09_22_30_followup/VERIFICATION.md)

### Research source and transfer

The outer transfer consists of `source.bundle`, `TRANSFER.json` and `MANIFEST.sha256` alongside the dossier. The transfer record identifies the commit, tree, exact bundle bytes, independent import and prerequisite. These three outer files accompany the Git tag. The [local release receipt](RELEASE_RECEIPT.json) inside the tag records the experiment and review bindings. The [finite implication ledger](THEOREMS.md) names the specific theorems exercised.

From a research checkout containing the prerequisite commit and the delivery folder, the following commands use a new detached worktree. In a fresh repository restore the preceding release first, using its verification instructions above.

~~~sh
mv_packet=model/candidate_laws/mamenas_visser/openwave/submission_preparation/rows_09_22_30_measured_sources
mv_tag=mamenas-visser-openwave-09-22-30-measured-20261129
git bundle verify "$mv_packet/source.bundle"
git fetch --no-tags "$mv_packet/source.bundle" "refs/tags/$mv_tag:refs/tags/$mv_tag"
git worktree add --detach ../mv-measured-sources "$mv_tag"
python3 -B "$mv_packet/replay.py" --source ../mv-measured-sources --hashes-only
~~~

Use a CPython 3.12 or later environment with the repository requirements to regenerate the detector acquisitions. Run the following in the restored root. The optional complete replay needs the repository's Lean toolchain and built mathlib/OPH modules. The shared checkout can retain other investigators' more recent candidate results. The isolated assessment and generated scorecards use only the previous release and this scoped amendment.

~~~sh
mv_packet=model/candidate_laws/mamenas_visser/openwave/submission_preparation/rows_09_22_30_measured_sources
python -B "$mv_packet/replay.py"
python -B "$mv_packet/replay.py" --repo-checks
~~~

### Checks on the exact studies

| Check | Result |
| --- | --- |
| Scientific records | The two core impulse and half-flux receipts, the two-triplet entry and arrival banks, the integer colour certificate/readouts and the native-sector receipt regenerated on CPython 3.12.6 with NumPy 2.3.5 and with the repository pin 2.5.3. SciPy was 1.18.1. |
| Tests | All 15 regressions in the four new studies passed on both environments. The two full relevant suites, comprising the Mamenas–Visser OpenWave studies, related submission tests and model evaluation, each passed 411 tests. |
| Theorem checks | Warning-strict Lean compiled the balanced impulse identities, positive-frequency cone, endpoint ground-work identities and protected-sector fringe exclusion. Earlier source-matched clock and exchange proofs also compiled in the isolated review. The colour spectral residual uses standard-library exact integer and rational arithmetic over all output words. [Study proof](../../row_22/anchored_colour/PROOF.md) |
| Integrated research | The assessment generator passed its comparison, both documentation checks passed, and the other 28 candidate assessments matched the prerequisite. The earlier promotion of row 22 and its signed calibration archive were reproduced. The complete main checkout already listed all three rows as Partial. |
| External-facing amendment | The four local patches applied in order against official OpenWave `88bc21747808ac6acca23d35e8f2c2372a4906e5`. All six staged research files matched the copies under `platform/`. The new standard-library program reproduced 2,340 output bytes twice. Both complete official linters passed. A separate reviewer independently reapplied the stages and cross-checked the study claims and the final proposed text. [Platform check](PATCH_REVIEW.md) · [Outgoing review](OUTGOING_REVIEW.md) |

The [checklist](CHECKLIST.md) records the remaining science and filing conditions. No publicly timestamped registration or external mark is inferred from these local transfers.
