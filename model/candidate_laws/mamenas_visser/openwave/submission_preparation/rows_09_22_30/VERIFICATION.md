# Reproducing the local source and the OpenWave draft

The source tag is `mamenas-visser-openwave-09-22-30-20261129`, with parent `603347a16a9f8342d412aa5735bf4245a50bcf34`. The law file’s SHA-256 is `1f40ce6529e93c5e946243bd0170ea474a4ba15c50816dda09942b25832d2bc9`. The release was assembled on an isolated checkout of the earlier Coulomb study. The shared research branch, its index and the preceding source tags retain their independent histories. The owner requested local preparation only. [Source identities](AUTHORITY.json) · [Local release decision](CHECKLIST.md)

## Scientific checks

| Check | Result |
| --- | --- |
| Six acquisition receipts | The monitored decay, same-product flight, new terminal-energy plates, static paired colour plates, fixed-wall cooling and native wave circuit reproduced their archival bytes. |
| Independent decoders | The decay decoder rebuilt four survival histories, the two charge bounds and 288 phase panels. The colour decoder reconstructed all 72 joint clock/sign tables. The wave reviewer checked 1,008 temporal banks, both clock calibrations, and actual wire retry tapes. [Decay review](../../row_09/physical_decay/CROSS_REVIEW.md) · [Colour review](../../row_22/native_separation/CROSS_REVIEW.md) · [Wave review](../../row_30/native_record/CROSS_REVIEW.md) |
| Same-emission handoff | The two-sided splitter, target clock basis and moving frequency on the physical routes were rechecked. A separate energy bank measured 1.500173 and 1.499534 original rungs per arrived moving specimen on the 320-cell board. The terminal decoder keeps all starts. [Same-product review](../../row_09/emission_flight/CROSS_REVIEW.md) |
| Compile and regression | The four new Lean files and the existing OPH lattice-phase theorem typecheck under Lean 4.29.1 with warnings as errors. The complete candidate and publication test suite passed 320 tests. |
| Review of the candidate reports | `python -m model evaluate --check`, the private-link checker, and the documentation-policy checker passed in the isolated release tree. The three projections also incorporate the already-recorded OW-20 clock correction in the parent evaluation register, which had preceded regeneration of the reports. The exact generated diff and integrated index hashes are provided. [Generated reports](GENERATED_SCORECARD.patch) · [Release index hashes](INTEGRATION.json) |
| OpenWave draft | Both standalone scripts ran twice with byte-identical output. The six-path patch applied after the M10.5 proposal with strict whitespace checking. OpenWave’s roadmap checker passed. [Clean upstream reproduction](PATCH_REVIEW.md) |

The OpenWave comparison environment used CPython 3.12.6, NumPy 2.3.5, SciPy 1.18.1 and pytest 9.0.2 on Apple silicon. The full computational source also has a separate replay against the repository requirements, including NumPy 2.5.3 and pytest 9.1.1. The release uses the project's matching Lean/Mathlib build for the standard imports. No new held-out filing record was drawn.

## Read the release on another checkout

The accompanying `source.bundle` contains the complete private series after the public OPH source below. The two sidecars `source.bundle` and `source.bundle.sha256` live beside this note in the shared workspace. Each identifies the finished Git object graph, so both are distributed outside the tree that they identify. The manifest inside the tag separately binds the reviewed mathematical and experimental sources, raw records, controls, research patch and cover. The Git tree binds the rest of the earlier supporting repository. [Content hashes](MANIFEST.sha256)

Starting in an OPH checkout with the public prerequisite commit, set `BUNDLE` to the full path of the accompanying file. A fresh checkout can obtain that public source from the OPH repository. [Public prerequisite](https://github.com/FloatingPragma/observer-patch-holography/tree/6bf94c39e82f255cdcab6e01a8593a3ba70c69d3)

~~~sh
tag=mamenas-visser-openwave-09-22-30-20261129
git bundle verify "$BUNDLE"
git fetch --no-tags "$BUNDLE" "refs/tags/$tag:refs/tags/$tag"
git worktree add --detach ../mamenas-visser-three-row-replay "$tag"
~~~

Inside the detached checkout, the two small Python scripts under this packet's `scripts/` directory work offline with the standard library. For the full receipt replay use the project Python packages. For a fresh Lean installation, build the imported OPH module in the project Lean environment before checking the new four files. A prebuilt cache matching this repository and its pinned Mathlib also works.

~~~sh
(cd Lean && lake build OPHScreen.ClockedMatterWaveRecords)
packet=model/candidate_laws/mamenas_visser/openwave/submission_preparation/rows_09_22_30
python -B "$packet/replay.py" --repo-checks
~~~

The isolated tag preserves three new row summaries and the row indexes from the release ancestry. The active research checkout also contains independent work on other rows, so its full generated evaluation can differ from the integrated snapshot. The main packet can still be verified there with `--hashes-only`. The platform patch has its own base and two-stage application order. [Upstream draft and baseline](PATCH_REVIEW.md)
