# Candidate and evidence identity (gate G7)

| Item | Identity and role |
| --- | --- |
| Candidate of this package | Reciprocal Seam, [`model/candidate_laws/reciprocal_seam/`](../../model/candidate_laws/reciprocal_seam/SPEC.md). Registered on 1 December 2026 (`4f0dc0847`). |
| Source revision of the research records | `8c75dd3273f23d10492b805878f27eda9b87b2d2`, repository main on 8 December 2026, from which the package was built. The hashes below are those of the files in the commit that adds this package; the last column marks the files that changed after that revision. |
| Revision of the hashes | The commit that adds this package, a descendant of the source revision. The OW-30 entry of the scorecard is identical at both revisions; the scorecard file as a whole differs. The acceptance review files enter with that commit. The table below marks each case. |
| Simulation release | `20261203-electric-seams-v1`. Level 202 radius-7,904 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` (source of the array's motif); Level 1 manifest `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`, seed 2026120113 (sphere arrivals); the settled-face receipt names the chart manifest `7b0cb2fbf44bc06bb86ce64ee9fb8cf8f8695e40c7859d21940c919c6df0f1ac` of the earlier Level 202 material archive and the law revision `161baf823dbdb809627b254cf5c2020964460dc2`. No replay in this package reads the archive. |
| Collider pieces named by the settled-face receipt | WebAssembly material kernel SHA-256 `bb543a71dbd433e89ea99f95dd25777201172ee400ff77139b658cf5275e1827` and field implementation SHA-256 `6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6`, as recorded in [flux-release.json](data/flux-release.json). |
| Official M10 pin | Interval Echo, `09f062f77f7f540f2783f128ae6314c5d8b818ea`, a different candidate. At the OpenWave head `a592cc61258c1f786aa7d8ceec5b17746bc5de3f` recorded by the [acceptance review](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/README.md) the row 30 cell is 🚧 ([cell at the recorded revision](https://github.com/openwave-labs/openwave/blob/c9b5707ac03285eb4c885115245ac2cd5e90273d/MODELS.md#L467)). |
| Pin move | A result on Reciprocal Seam is a result on a different candidate until the pin moves. A pin move is the owner's decision and is open. The [repin proposal](../PR_Repin_Reciprocal_Seam/PR.md) is a separate document. |
| Free evolution of the candidate | The array result uses a continuous exposure that the record calls an apparatus setting. One definition of free evolution for the candidate is an open owner decision. |

## Data copies

| Package file | Source path | SHA-256 |
| --- | --- | --- |
| `data/cell-readings.json` | `model/candidate_laws/reciprocal_seam/openwave/row_30/cell-readings.json` | `0d821754ce186a60ea8241fb6b5b5c11bb45011fa7c9a66554e9fd328616e3cc` |
| `data/cell-spectrum.json` | `model/candidate_laws/reciprocal_seam/openwave/row_30/cell-spectrum.json` | `778eba0fc84388d7d4d57a8a075e4eac80c4a36c6b2a2e96c3273069455a3a10` |
| `data/flux-release.json` | `model/candidate_laws/reciprocal_seam/openwave/row_30/flux-release.json` | `2e6df23f40340a75bb1dc1243ef9fcae68473c1e9f0ea20fdb865143e9545c78` |
| `data/port-graph.json` | `model/candidate_laws/reciprocal_seam/openwave/row_30/port-graph.json` | `d7568be62c9f7a5ea969fcfa23fc5760dafa781e052308bc879e063b28d4d875` |
| `data/row30-winding.json` | `model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/row30-winding.json` | `24358cbc17b97ed72cad19175399617af1d80ff4dc9d1aab2eb10dfdfe499612` |

Each copy is byte-identical to its source.

## Research files the package rests on

"Same" means byte-identical at the source revision `8c75dd3`; "differs" and "absent" are stated beside the file.

| Path | SHA-256 in the commit that adds this package | At `8c75dd3` |
| --- | --- | --- |
| `model/evaluation/openwave_criteria.json` | `5f69a25e35aff81bac8aa2397bcaec8158eeb75617903e07ef71843ac258fb3b` | other rows changed after `8c75dd32`; the OW-30 entry is unchanged |
| `docs/OPENWAVE_SUBMISSION_GUIDELINES.md` | `9677e6d105b5c481ba24596e6e7ffcd202d8b9b5a3aeaedf0d4a8307280994e7` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/acceptance_review/README.md` | `ca69c73b2380b3cbe5acb062ca3aa93f63d2607fe461d610cec658d700b8dd00` | absent at `8c75dd32`; enters with the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json` | `fd2f823503e3484eba31e27c932e487b37374c265f764f531c1bc5fe24571c77` | absent at `8c75dd32`; enters with the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/solutions/row_30.md` | `3853976a7121f73ad577fa615224f3195860f09c3689949cc21e94bf56cad0df` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/README.md` | `8d67b68b01741439a4fd8e543793b8b76a6015101d927a39451cd4461f7e7641` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/CELL_SPECTRUM.md` | `d964ba154f02c0b69a4b422eef9025d3ab418776bf5a1c0ff410e1ced51eb7ae` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/cell_spectrum.py` | `155b0e094cbc001c00a039206e46280f174aadc52ed881951732e46c180ed15b` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/test_cell_spectrum.py` | `a31652fab0c3727f8218932fd09869f42bfe1b59041e5ce68787e8a925c8a65b` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/cell-spectrum.json` | `778eba0fc84388d7d4d57a8a075e4eac80c4a36c6b2a2e96c3273069455a3a10` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/CELL_READINGS.md` | `e3c09bae581dfb163017916287270715d0882020e02bee5ec0afa857c0243442` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/cell_readings.py` | `45165eb6e32a07a7e1b50e06e9575aaeda94cafbc9929da00c6b32c94276c0e7` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/test_cell_readings.py` | `2b0649729fdb49fc5c482360132528cc817a114e01cbba2137de77b3424439a9` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/cell-readings.json` | `0d821754ce186a60ea8241fb6b5b5c11bb45011fa7c9a66554e9fd328616e3cc` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/PORT_GRAPH.md` | `3b20945f4e9d474a42c2cfc046f8f37cee465869a372018ddf1ab712f3539d09` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/port_graph.py` | `fecd8c339c30df5be39390c0ffa953ca42aaf95da1ee6a2e303466731c97ac83` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/port-graph.json` | `d7568be62c9f7a5ea969fcfa23fc5760dafa781e052308bc879e063b28d4d875` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/PORT_TRANSFER.md` | `3c8ae34689d4bcce90f4671587e103c5e065ba1f8c62e87de5e05751a6c6c22e` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/port_transfer.py` | `28ba1e400adce145346955def7ca05862ee6c6ab8f2f14b3d1f6130f904f0587` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/port-transfer.json` | `48312ce74cd08f654a66d58652c5dd30b42815bb13a278420b4c0abbf695fa36` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/FLUX_RELEASE.md` | `f913d53b3e050280745ec93f4ff352ae2eed0a995d69ecff4cc347d785cfbdac` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/flux_release.mjs` | `ac2c6262321563f79082abdc1254aff36f00833e0f8b53b160050cc76622bbb8` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/flux-release.json` | `2e6df23f40340a75bb1dc1243ef9fcae68473c1e9f0ea20fdb865143e9545c78` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/SettledMatter.lean` | `8a5cc6e7f6df028b918bc43f6b534233ae492cdc99c4329e6ab888b25a858aac` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/FIELD_TAG_CONTROL.md` | `c4c7b42835feb4f6d32c179530b1ff5548710990d5e8432eb4f8d9e71e6b148a` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/field_tag_control.mjs` | `25ca88184260eeb38761cbdda7881cc9b19da2b7f757a9a67ebe5e0aae0bad5f` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/camera-matter.json` | `cb1bb62ecba3fc16e9466a96c2003b935a027136b8d5e2d47d6382b8e232f01b` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/matter-readings.json` | `9e4c91299cda78bd5551e33571ff5eff7367e5c4c383dddab5eb18c7f24f6df1` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/matter-transport.json` | `d068d97edd15763a19cda4650474fac3788104d66f9583a005bf6dcab3bebad4` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/routed-matter.json` | `6f9317bd7e63c3c2554345f3ffc4423d11f9e84ed6556a3feaebd75f790eb963` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/orientation-transport.json` | `539f7dda7b01101428532a7a981c9384646f619c2fe1ceb5a8cad26236437a03` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/material-routes.json` | `93bf317115311848c905da56f2d79dad342e9bf8cf3061f989f63d993323e415` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/material_routes.py` | `b8dd308c68ab29947b9ed92bc74d15590cacb40c4a8aaed66629fdfae24238f6` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/MaterialRoutes.lean` | `5054443e2d3629111ec347a32b3c612e1bc3d27af2157ac67193303c33c10acc` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/arrival-reader.json` | `98afd21736fd6e7ff8fa43bf9eae18022c57f5e1315af5e16470338957931a31` | same |
| `model/candidate_laws/reciprocal_seam/openwave/row_30/reconstruction/results.json` | `089eb502425a670ea5bc3495eb6570d3fd0465e4303625c3427c129c928fe24d` | same |
| `model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/README.md` | `8090f4fe4419438489bb3bb0b8b7d8852a2a3098ce49a6dd617d4923ffb3a2e8` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/row30_winding.py` | `a2460eceaa9bd009d80928c7ce4a8ad5791fdcbcbd0f04aeae95fc343575b61c` | same |
| `model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/row30-winding.json` | `24358cbc17b97ed72cad19175399617af1d80ff4dc9d1aab2eb10dfdfe499612` | same |
| `model/candidate_laws/reciprocal_seam/openwave/premises/free_body/README.md` | `c211317be1932a662bbcf2d0a5ded410dbe632488832c8c11d569bcf852154db` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/openwave/premises/free_body/FreeBodyCensus.lean` | `3f7db68b1b55f1d052d0c637f9dd6452470573e1de7c6a56d719d2f0598f33b6` | same |
| `model/candidate_laws/reciprocal_seam/openwave/experiments/one_body_or_relay/README.md` | `aae620b27cfd886c2e13e66fa329fda2a4ce0a5fe79aaa3e69ac468d7534c5ae` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/experiments/joined_seam/replay.py` | `d777cf61d5647650e452575ffcd6a68ab5aa636987ebf69145db801bc0566806` | same |
| `model/candidate_laws/reciprocal_seam/SPEC.md` | `2ad70fc0230d88d299fde295ea3cdc0b0e8025b3179d5d76ab1ac978c8ab0551` | changed after `8c75dd32`; hash of the file in the commit that adds this package |
| `model/candidate_laws/reciprocal_seam/runs/level202-r7904/manifest.json` | `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` | same |
| `Lean/Geometry/MassShellKinematics.lean` | `fc5014a35da01b0ae3a9ac64c43e9669ff7716471aa622d6df3b32944b2919cd` | same |
