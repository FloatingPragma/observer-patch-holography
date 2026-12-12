# Source pins and artifact custody

OPH scientific review baseline: `b9a1a5f7feaaf03cb658448feadc738e427e72f1`. LDC native core: `f83aeb4904beaea38672b5a3d8ba7ace2b48e734`. Registered programme task: `4f0dc0847d8df5ded7025698ce2cc5f6282ca6aa`.

The added row-specific acquisition is supplied in this package. It is not present at the LDC core pin. Install its exact two custody copies using the README commands, retain that core git HEAD, and acquire into a fresh directory. Runtime source and experiment hashes are separately bound in the receipt.

The antecedent source receipt captures the 13c9 source before the full-sphere paper integration. The source analysis used for this package is the b9 baseline; native current, frame and electric implementation hashes agree, while the SPEC text hash changes. The LDC acquisition uses its own fixed core and added-source hashes throughout.

| LDC file | SHA-256 |
| --- | --- |
| `src/electric.rs` | `000560947db08f7aaa06d698092c4b775c3e9f0c7b138b739610e3193c139c28` |
| `docs/LSS/electric-field.js` | `6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6` |
| `docs/LSS/work-bay.js` | `abfa5923c5220871ef23eeda3f6d88d944118a27357dccba313391328d6d8f9f` |
| `docs/LSS/work-bay-runtime.js` | `c9155b8d08f04e12f94aed70554b66ece2add516bc779e19444f8a28ba5c248a` |
| `docs/LSS/engine/lss.wasm` | `2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916` |
| `science/row12_character/PROTOCOL.md` | `8cb534850bd4cc167435363959e41aab7effe1252285d8bd9e443632c371013e` |
| `science/row12_character/experiment.mjs` | `8e57521aa9a6bc9460b711c5a5da720aab4987ca20d4614b1e3de9e4744e1da0` |

| OPH source file | SHA-256 |
| --- | --- |
| `model/experiments/joined_seam/current_epoch.py` | `e84de46ad683e722cade9bac1bf97a3ac47f719b0994b022da370e11850b981d` |
| `model/candidate_laws/reciprocal_seam/openwave/row_01/regional_moments.py` | `038e3d8a573495970f7eb0a483d68bbfdcab9c6206cc3c574a37835ca1002d2b` |
| `model/candidate_laws/reciprocal_seam/SPEC.md` | `a3eee7e694787832df84943aa197bb61171c6bb86255f68c873bd8aeea579b5b` |
| `model/candidate_laws/reciprocal_seam/electric.py` | `990a421bad592d30eed5459e770b384b2e7720faafda13c3e87ad98f4c3de76d` |
| `model/experiments/joined_seam/program_turn.py` | `395ce87ebb8a93bb78f64ffaf4eeccce0bfaf55e9f51202b27a606b281c1f0ad` |
| `model/experiments/joined_seam/PROGRAM_TURN.md` | `6db2b1b7add541ecfe88e246387eaca6065683730fb0ef8ba631b07574023e22` |

`SHA256SUMS` binds this package. `evidence/MANIFEST.sha256` binds its scientific subset and is checked by the standalone headline. The outgoing upstream candidate pin and prospective source manifest are pending G1 and owner filing; no commit identifier is invented for them.
