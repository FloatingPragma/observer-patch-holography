# Candidate and evidence identity (gate G7)

| Item | Identity and role |
| --- | --- |
| Candidate of this package | Reciprocal Seam, [`model/candidate_laws/reciprocal_seam/`](../../model/candidate_laws/reciprocal_seam/SPEC.md), with its declared electric comparison ([electric.py](../../model/candidate_laws/reciprocal_seam/electric.py)) |
| Source revision of the research records | `8c75dd3273f23d10492b805878f27eda9b87b2d2`, repository main on 8 December 2026. Every research file below is byte-identical to that revision except where the table says otherwise |
| Revision of the hashes | The commit that adds this package, a descendant of the source revision |
| Simulation release | `20261203-electric-seams-v1`. Radius-7904 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`; complete Level 2 manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`, as the [profile receipt](data/tagged-profiles-result.json) states. The row 14 profile needs no archive read; the archive manifests are checked by the full research check, which this package did not run |
| Official M10 pin | Interval Echo, `09f062f77f7f540f2783f128ae6314c5d8b818ea`, a different candidate ([assessment](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json), `official_m10`). Its row 14 cell is 🚧 at OpenWave [`a592cc61`](https://github.com/openwave-labs/openwave/blob/a592cc61258c1f786aa7d8ceec5b17746bc5de3f/MODELS.md#L449) |
| Pin move | A filing on Reciprocal Seam carries a pin move ([repin draft](../PR_Repin_Reciprocal_Seam/PR.md)). Proposing it is the owner's decision, and it is open |
| Formal checker | Lean `leanprover/lean4:v4.29.1` ([Lean/lean-toolchain](../../Lean/lean-toolchain)). Not run for this package |

No clause of this package is borrowed from another candidate. The Interval Echo results in the OW-14 entry of the scorecard are reported in [PREMISES.md](PREMISES.md) as another candidate's and transfer nothing.

## Research files the package rests on

SHA-256 of each file in the commit that adds this package. "Same" means the Git blob equals that of `8c75dd3`.

| Path | SHA-256 | At `8c75dd3` |
| --- | --- | --- |
| `model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/README.md` | `bc8b210340712c43c5cc8b4375b5a9aa603471578ee358cbbd906f2980bdf7ca` | same |
| `model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/result.json` | `bfc711e0f48677c4f8c079ff4a2cde1b9e96b06c2e0b47e257714816bb379bbe` | same |
| `model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/check.py` | `289692cae42f7cbb569875cf720d5ebec4442ac953188751bfe313882b81a04c` | same |
| `model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/Profile.lean` | `17c52dbf64fc3764dec193baa7794d6275b531d4bfd1a0da596e79f10aa86f03` | same |
| `model/candidate_laws/reciprocal_seam/openwave/solutions/row_14.md` | `10a72c1a8475872c6c1c61eb8325c8d5ee05b1fbd42d192121d20e5008222787` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/row_13/README.md` | `9d6624e44ca335dd00715d1c544ffe06ef8cb9ff1aa58ef2a6f62346e944a4f4` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/row_13/TAGGED_COMPOSITES.md` | `54ae7593ac4e252ff17b200c2c2e588c880da65e300af488aa13f80159d02f70` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_13/TRANSFER.md` | `1a12d426f3a9cd47d7351df999f356cebb3401611048dac72f724394ee172c3a` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_13/tagged_composites.py` | `28a1a5f43666749de66de4b4dd55b6404f9fa610e5b37ca51d039422c023e2d3` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_13/tagged-composites.json` | `918cc601b333f6f44738d0f2bd23b674828c5a0564ad963e88d7e436146d87f0` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_13/transfer_barrier.py` | `76e1b71b5d29d3ade6e9f68ffdd416f78d8d560fac426e152c858bb022bc9515` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_13/transfer-barrier.json` | `3149d1188ff7a0e646fa63fa3a9afa63149b092cd3856b55c2827a4a7bc07661` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_12/colour_string_tests/separation-work.json` | `c42bc001873a865d964048336c51c8ece1d0c9e4643555ef655bc2333dc86a8c` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_04/QUIET_SELECTOR.md` | `44b7f7c1a45a392f9bf97ddd07fc2d823fba4fa346a865624d7cb91cc45c4f32` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/SeamField.lean` | `e1e40bd1ecc751a8269ae9a0ba17aa4f48872407fe00f8e270e533e200a2d06c` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_12/StringEndpoint.lean` | `e097e5c29aaf34a6252ee1230b59d0a7cc908b81d053962a1410816b3b43d80a` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_02/native_mass_identifiability/NativeMassIdentifiability.lean` | `086285220589cff2e17a8c8b2e3316be07ac552c275d55a2bdff121cf35aab82` | same |
| `model/candidate_laws/reciprocal_seam/openwave/premises/free_body/README.md` | `c211317be1932a662bbcf2d0a5ded410dbe632488832c8c11d569bcf852154db` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/electric.py` | `990a421bad592d30eed5459e770b384b2e7720faafda13c3e87ad98f4c3de76d` | same |
| `model/candidate_laws/reciprocal_seam/SPEC.md` | `2ad70fc0230d88d299fde295ea3cdc0b0e8025b3179d5d76ab1ac978c8ab0551` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/executable_model/carrier.py` | `327fc33189ff6242f7367f625a3f70d97167e79bd4f8a740266d7eb09e237bbd` | same |
| `model/evaluation/openwave_criteria.json` | `5f69a25e35aff81bac8aa2397bcaec8158eeb75617903e07ef71843ac258fb3b` | other rows changed after `8c75dd32`; the OW-14 entry is unchanged |
| `model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json` | `fd2f823503e3484eba31e27c932e487b37374c265f764f531c1bc5fe24571c77` | absent at `8c75dd32`; enters with the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/acceptance_review/README.md` | `ca69c73b2380b3cbe5acb062ca3aa93f63d2607fe461d610cec658d700b8dd00` | absent at `8c75dd32`; enters with the commit that adds this package |
| `docs/OPENWAVE_SUBMISSION_GUIDELINES.md` | `9677e6d105b5c481ba24596e6e7ffcd202d8b9b5a3aeaedf0d4a8307280994e7` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `Lean/lean-toolchain` | `7dc000621e0046d1aada809e2b7177e64454645cf4c741e9daaf79c99ec2e7a2` | same |

## Data copies

Byte-identical copies in [`data/`](data/), 236 KB in total.

| Package file | Source path | SHA-256 |
| --- | --- | --- |
| `data/tagged-profiles-result.json` | `model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/result.json` | `bfc711e0f48677c4f8c079ff4a2cde1b9e96b06c2e0b47e257714816bb379bbe` |
| `data/tagged-composites.json` | `model/candidate_laws/reciprocal_seam/openwave/row_13/tagged-composites.json` | `918cc601b333f6f44738d0f2bd23b674828c5a0564ad963e88d7e436146d87f0` |
| `data/transfer-barrier.json` | `model/candidate_laws/reciprocal_seam/openwave/row_13/transfer-barrier.json` | `3149d1188ff7a0e646fa63fa3a9afa63149b092cd3856b55c2827a4a7bc07661` |
| `data/separation-work.json` | `model/candidate_laws/reciprocal_seam/openwave/row_12/colour_string_tests/separation-work.json` | `c42bc001873a865d964048336c51c8ece1d0c9e4643555ef655bc2333dc86a8c` |

The two row 13 receipts name `separation-work.json` by its SHA-256 (`source_sha256` and `chamber_sha256`). The headline check verifies both bindings.
