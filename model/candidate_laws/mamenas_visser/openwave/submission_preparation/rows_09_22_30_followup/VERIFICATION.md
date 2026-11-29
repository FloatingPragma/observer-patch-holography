# Reproducing the three row follow-up

The local source tag is `mamenas-visser-openwave-09-22-30-premises-r2-20261129`. The incremental bundle contains both the initial scientific snapshot and the follow-up replay work. Its only prerequisite is the previous three-row source commit `2cc51dde88f51960dc82a6c23d30d1f15ad85aa8`. The files `followup.bundle` and `followup.bundle.sha256` are in this directory in the shared checkout. The preceding 74 MB source bundle is in the previous release directory. [Previous source and transfer instructions](../rows_09_22_30/VERIFICATION.md) · [Public platform and source pins](AUTHORITY.json)

| Verification | Result |
| --- | --- |
| New numerical acquisitions | Recomputed the corrected donor–collector recoil and the eight-site conversion, the sharp colour twist and pinned cohorts, the autonomous-wave returns, the spontaneous polarization front, the material-component calculation and the local booking beyond a cut. The eight receipts reproduced their archived bytes. |
| Independent controls | The recoil decoder checked the cold false herald and modular aliases. The colour reviewer independently reconstructed 396 static probabilities using integers. The wave reviewer independently decoded the ordinary returns, retained signs and first-negative bins. A separate auditor rebuilt the polarized response and another checked the complete boundary counters. [Review ledger](AUDIT.md) |
| Original large-screen science | All six complete gateway files and three first-sweep sign files matched the formation archive manifest. Four source components have complete boundary certificates. A second reviewer reconstructed the level-13 peer geometry independently. The origin has 54 possible first-hand ports on nine owners, and source 31,807 has 28 on six. The two enrollments have four and one actual exterior reporters of a negative sign in the earlier formation preparation. The offline check uses the packaged records. The full-drive check also authenticates them against the original files. [Archive method](../../row_30/polarized_front/archive_components/README.md) · [Observer decoder](../../row_30/polarized_front/archive_components/observers.py) |
| Repository and formal verification | The model evaluator reproduces the scorecard and evidence projections. The private-link and docs-policy checks pass. The release test targets include the original 335 tests and six new regressions covering the acquired counts and detectors. The four new Lean files compile with warnings as errors under the repository's Lean 4.29.1 and Mathlib version. |
| Upstream research amendment | The five-path follow-up patch applied cleanly after the two prerequisites. All three compact author programs ran twice with stable output, the roadmap lint and links passed, and the patch changes only the M10 research area. [Exact clean-platform result](PATCH_REVIEW.md) |

## Replaying the original observations and drawing fresh controls

Two of the eight acquisition programs use NumPy distribution routines whose numerical implementations changed between versions. With the method used at acquisition, both environments regenerate the original banks from their seeds and detector probabilities, including every integer count. The release reader also checks a fresh execution of the installed sampler. The scientific distinction matters because the counting intervals assume ideal independent draws. The finite measurement identities can be checked directly from the native operators.

* **Row 9.** Every one of the 10,436 vectors of outcome probabilities is bit-identical across versions. With the newer sampler, some control counts change, including the eight-owner cold-donor counts. The zero-winding recoil and the measured counts that enter the independent mass-scale comparison agree exactly. Both sets of draws pass the original 40-arm detector check. [Sampler, signed bytes and changed counts](../../row_09/recoil_endpoint/portability/README.md)
* **Row 22.** Both submitted centre-twist receipts regenerate directly and byte for byte with each installed NumPy. The independent transfer calculation also verifies the 396 static comparisons. [Static source and independent operator test](../../row_22/native_twist/CROSS_REVIEW.md)
* **Row 30.** The ordinary formation records, all conditional predictions, and the independent polarization and boundary receipts agree across versions. Fresh sampling changes some sharp-comparison counts. Both sets yield 72 of 72 ordinary comparisons compatible with rest, 69 of 72 resolved translation controls and 18 of 18 exclusions of the undamped return. [Sampling reconstruction and complete retained banks](../../row_30/autonomous_modes/portability/README.md)

The local calculation used CPython 3.12.6, NumPy 2.3.5, SciPy 1.18.1 and pytest 9.0.2 on Apple silicon. A second clean environment used the repository’s pinned packages, including NumPy 2.5.3 and pytest 9.1.1. The standard-library reviewers and the three compact OpenWave scripts run offline. The Lean checks use the project's matching dependency cache. The scoped manifest covers the code, primary data, receipts, reviews, platform patch, source hashes and methods. The eight integrated indexes and generated reports are verified separately to preserve concurrent work in the shared source tree. [Content checks](MANIFEST.sha256) · [Integrated files](INTEGRATION.json) · [Generated report changes](GENERATED_SCORECARD.patch)

## Using the source

In an OPH repository that has the prerequisite commit, set `BUNDLE` to the absolute path of `followup.bundle`. Git verifies its object graph and names its required parent.

~~~sh
tag=mamenas-visser-openwave-09-22-30-premises-r2-20261129
git bundle verify "$BUNDLE"
git fetch --no-tags "$BUNDLE" "refs/tags/$tag:refs/tags/$tag"
git worktree add --detach ../mv-observer-premises "$tag"
~~~

From that detached root, with the project Python environment, run the following. The first command also works in the active research checkout. The complete replay checks the integrated scorecard on the specified release tree and runs the new Lean files in its prepared Lean environment.

~~~sh
packet=model/candidate_laws/mamenas_visser/openwave/submission_preparation/rows_09_22_30_followup
python -B "$packet/replay.py" --hashes-only
python -B "$packet/replay.py" --repo-checks
~~~

The public-facing amendment and the full scientific source have separate baselines. The previous candidate nomination and draft tasks are prerequisites for the new OpenWave patch. [Patch order and hashes](PATCH_REVIEW.md)
