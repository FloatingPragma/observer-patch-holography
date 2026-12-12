# Candidate and evidence identity (G7)

**Local grade Partial. Filing verdict HOLD.**

| Item | Identity and role |
| --- | --- |
| Candidate of this package | Reciprocal Seam, [`model/candidate_laws/reciprocal_seam/`](../../model/candidate_laws/reciprocal_seam/SPEC.md), with its electric seam rule and source-free face step ([electric seams](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams)). Native electric implementation `model/candidate_laws/reciprocal_seam/electric.py`, SHA-256 `990a421bad592d30eed5459e770b384b2e7720faafda13c3e87ad98f4c3de76d`. |
| Source revision of the research records | `8c75dd3273f23d10492b805878f27eda9b87b2d2`, repository main on 8 December 2026, from which the package was built. The hashes below are those of the files in the commit that adds this package; the last column marks the files that changed after that revision. |
| Simulation release | `20261203-electric-seams-v1`. Native manifests, as the [camera record](../../model/candidate_laws/reciprocal_seam/openwave/row_20/CAMERA_VOLTAGE.md) states them: radius 2,582 `51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1`, radius 3,000 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`, radius 7,904 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The radius-24 camera is the [row 04 phase aperture](../../model/candidate_laws/reciprocal_seam/openwave/row_04/phase-aperture.json), SHA-256 `de1d0a637387f348154a8cbeba6578b70a9e062789adac0b318fba2596782020`, which every camera receipt binds. The archive itself is not needed for the package check. |
| Official M10 pin | Interval Echo, `09f062f77f7f540f2783f128ae6314c5d8b818ea`, a different candidate. Row 20 is 🚧 on it at OpenWave `a592cc61258c1f786aa7d8ceec5b17746bc5de3f`, as the [assessment](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json) records. |
| Pin move | A filing on Reciprocal Seam carries a pin move. The [repin draft](../PR_Repin_Reciprocal_Seam/PR.md) is separate. Whether to propose it is the owner's decision, and that decision is open. |
| Upstream wording | OW-20 as recorded in [openwave_criteria.json](../../model/evaluation/openwave_criteria.json), source [MODELS.md at `d4fc3e40`, line 124](https://github.com/openwave-labs/openwave/blob/d4fc3e4046c472f4ad38468df8dddfa1f97bac97/MODELS.md#L124). The upstream default branch decides. |

## Research files the package rests on

SHA-256 of each file in the commit that adds this package. "Same at 8c75dd32" means `git diff` against `8c75dd3273f23d10492b805878f27eda9b87b2d2` is empty for the file.

| Path | SHA-256 | At 8c75dd32 |
| --- | --- | --- |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/README.md` | `a9ca5c50596e26f41fff3f044a4274bf9c99f3195b5e767a0e470398ec932855` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/CAMERA_VOLTAGE.md` | `9df9b25e0d6a548c16c0f5c91153d83b5159ecd03ff101dfbc3bf8cbd8ce2051` | same |
| `model/candidate_laws/reciprocal_seam/openwave/solutions/row_20.md` | `68684b2f2dbf72f2f22297cd5897e9bbe5fe6763279872101711444270d70e42` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/terminal-voltage.json` | `fc23e96800df7cbcbdd91e5d8d8cef3496c087891517285d18363715fac57aa5` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/camera-shells.json` | `d1813bc680fe7af2ebe81680706ac44c5cc5e4b6301643e587372f210c17eb24` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/route-memory.json` | `4068eedd8a40235b7e4baeac2eb722c3c430138fa015cc3a87002819d4b7d9d6` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/camera-electrostatics.json` | `a024bc71a794afa7bff870e67960431d821b34a230943e6b8e7f94b7f34b5117` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/terminal_voltage.py` | `1ac6029ddb25ad5a41718ef38fcce5787075d5fba856478a26d15d48357c28cd` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/camera_shells.py` | `cac26cddcf92df247ff7577fb666edfcb2b77b7e313cb37535170dae307579e2` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/camera_electrostatics.py` | `5404e0e87b5371fb3f6b8490b5bd21047c9c1c7928d7c852707d6d03efb38fad` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/route_memory.py` | `14afe92ff9c640649c0cff29b12dd1d00c704ce1a529a1b12925bb553ce2c800` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/voltage.py` | `bbfbd8733a2c8e317c973a2e5b0f7983c09e8d4d9bf573092d87cc8f6f52afd9` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/electrostatic.py` | `63d46b38a37d67fda75fd92c75fbf8793d264d203fe91cd5d406d6af649921ac` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/test_camera_shells.py` | `dd50d5b2f8e55eda117087d3ef686cee7451a3ffdf8153efb84b4dd3ee1c4b99` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_20/test_terminal_voltage.py` | `40293b43c8ae1b4a01af88eabc5b663fdb455eee5f72f93329fb5455e6f1c4e6` | same |
| `model/candidate_laws/reciprocal_seam/electric.py` | `990a421bad592d30eed5459e770b384b2e7720faafda13c3e87ad98f4c3de76d` | same |
| `model/candidate_laws/reciprocal_seam/SPEC.md` | `2ad70fc0230d88d299fde295ea3cdc0b0e8025b3179d5d76ab1ac978c8ab0551` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/row_04/phase-aperture.json` | `de1d0a637387f348154a8cbeba6578b70a9e062789adac0b318fba2596782020` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_04/catalogue-phase-inputs.json` | `481d7a4b24fb6a8564d9a9f35ee163f742d76278d76b380609a537eba26918ba` | same |
| `model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/README.md` | `8090f4fe4419438489bb3bb0b8b7d8852a2a3098ce49a6dd617d4923ffb3a2e8` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/SeamGain.lean` | `242d3fc1fadb1b3e2b13f5317c74befcc8c471c9fe89f438e74497b7f4136797` | same |
| `model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/README.md` | `4a1f65f58d38e39e98adaf5cafd1b9cc261b66aa9f10a60f675edcc6bda796a8` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/SeamField.lean` | `e1e40bd1ecc751a8269ae9a0ba17aa4f48872407fe00f8e270e533e200a2d06c` | same |
| `Lean/Geometry/InverseSquareShellLaw.lean` | `eaea561833aa72453d23a8e5eb6505cc8509990666e2f20ecb22e2aae78edfeb` | same |
| `docs/OPENWAVE_SUBMISSION_GUIDELINES.md` | `9677e6d105b5c481ba24596e6e7ffcd202d8b9b5a3aeaedf0d4a8307280994e7` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/evaluation/openwave_criteria.json` | `5f69a25e35aff81bac8aa2397bcaec8158eeb75617903e07ef71843ac258fb3b` | other rows changed after `8c75dd32`; the OW-20 entry is unchanged |
| `model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json` | `fd2f823503e3484eba31e27c932e487b37374c265f764f531c1bc5fe24571c77` | absent at `8c75dd32`; enters with the commit that adds this package |

## Data copies

The four files in [data/](data/) are byte-identical copies of the receipts of the same names in `model/candidate_laws/reciprocal_seam/openwave/row_20/`, with the SHA-256 values listed above. `headline.py` checks the hashes before it reads them.

A public filing needs a commit of this repository that holds this folder, a tag on that commit and the owner's decision on the pin. None of these exists for this package.
