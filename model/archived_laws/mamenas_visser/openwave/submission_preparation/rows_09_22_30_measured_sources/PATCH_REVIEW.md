# Local OpenWave amendment verification

The staged historical research amendment applies cleanly to the previous local OpenWave drafts. Its 260,354 bytes have SHA-256 `2f50576464761542875f5bfa966bc2e57d962e1ce01d0b20cfc8a78d065b3c59`. The 3,354 added lines introduce a standard-library experiment, its readable integer and geometry data, a findings note and one link in each of three existing research tasks. The three row verdicts remain HOLD. No upstream action was taken. [Frozen patch](platform.patch) · [Historical findings](platform/findings/m10_6_8_measured_sources.md)

| Version | Git identity |
| --- | --- |
| Upstream base | `88bc21747808ac6acca23d35e8f2c2372a4906e5` |
| Local parent including preceding audited drafts | `aa5a2ee0ad86e48602be4a87e4ba8c7c383dca60` |
| Parent tree | `33ea3ea3ce6bc2dc14a4a5263ca3c2908505fcc4` |
| Staged and clean-applied tree | `d337f94a557fd72299d8cb8386c0c71045e94e35` |

The outgoing checkout kept its parent HEAD. The export used `git diff --cached --binary --full-index --no-ext-diff`. A separate local clone selected the same parent with an empty initial index diff. Both `git apply --check --index` and `git apply --index` succeeded there. In each checkout `git diff --cached --check` passed and `git write-tree` returned the staged tree above. The clean checkout contained exactly the following six staged paths under `openwave/xperiments/m10_oph/research/`. They matched all six local mirrors byte-for-byte, and every relative link in the three task notes and the new findings resolved.

| Research path | Bytes | SHA-256 |
| --- | ---: | --- |
| [data/m10_7_colour_trials.json](platform/data/m10_7_colour_trials.json) | 236,274 | `188eeff68bb6bbd14e62047e9bbecb9aa1dbf10e3db5f8b6aad4fb3578b5a4cb` |
| [findings/m10_6_8_measured_sources.md](platform/findings/m10_6_8_measured_sources.md) | 5,178 | `464af6845b76159c52e92d2831bd7edeabb094930f39c6ea0b7fd83ce89ece16` |
| [scripts/m10_6_8_measured_sources.py](platform/scripts/m10_6_8_measured_sources.py) | 10,977 | `16fb139c3f3bbad8197a74bc722959cd66178c42abf54de3a3e81ef27504f95e` |
| [tasks/m10_6_task_details.md](platform/tasks/m10_6_task_details.md) | 2,397 | `399b2504f147a0499d69097f57d8102b4ae7f5121b218300b0a963c3b5def6e1` |
| [tasks/m10_7_task_details.md](platform/tasks/m10_7_task_details.md) | 2,371 | `d59fec3e7347bc36beb994ddfc6e44bf94641b8c68a4cf95b088de58ecfdb2a8` |
| [tasks/m10_8_task_details.md](platform/tasks/m10_8_task_details.md) | 2,489 | `ec00be24387b466ff1f6feb67946bbec2151a586c03c966c36c59f64cf3ead49` |

## Clean headless replay

CPython 3.13.7 ran each program twice from the clean-applied OpenWave repository root with `python3 -I -B -W error openwave/xperiments/m10_oph/research/scripts/PROGRAM.py`. Each pair of runs returned identical stdout and empty stderr.

| Program | Elapsed seconds | Output bytes | SHA-256 of stdout |
| --- | --- | ---: | --- |
| `m10_6_8_measured_sources.py` | 0.755, 0.761 | 2,340 | `391a9c8214f7463321ab656cd8e03d0f134b85cc32dcbdd548a92414167b2672` |
| `m10_6_8_observer_followup.py` | 0.066, 0.068 | 1,580 | `480ef2687941132124fd91b449c6124c68c17183c1bd8d0915ea18778856d1d1` |
| `m10_6_7_observers.py` | 0.042, 0.044 | 133 | `c23bcf32426a2362c7881ca4ba58d04b82d2b6f374548a0a98b45d953205ced5` |
| `m10_8_matter_wave.py` | 0.037, 0.043 | 1,154 | `7ee92cfeced4b5f5081d69e76d1a7f50e41337411d956e46f3b559d0cdd85c81` |

The new program produced both emitting signs at 1/4 per original start, zero cold or separate false emission, and opposite payload/support winding. The native coin on the collected stock gave a guide inertia of 1.210740422 and opposite signed velocities on each of the three registered owner rings. The standard-library colour operator independently reproduced all 19 pairs of exact rational bounds from the primary receipt. All 60,458 integer amplitudes match the decompressed trial archive. All 14 lengths large enough for six excitations had positive residual norm in that sector. Replacing one nonzero trial component at lengths 6 and 19 widened each certificate beyond 10⁻⁶ exchange units. At the 20-cell forward stop in the phase experiment, native current-owner Y was 0.002762136 and joint material Y was 0.000172633. A coherent physical address permutation passed both control recurrences at numerical precision. The reported draws in the findings are identified with the full historical source runs. [Decay and recoil](../../row_09/closed_impulse/README.md) · [Static work](../../row_22/anchored_colour/README.md) · [Joint sector receiver](../../row_30/sector_fringe/README.md)

The clean checkout included all official model-linter input globs. The roadmap linter passed on eight roadmaps and 31 scoped tables. The model linter passed on 217 summary cells and their 217 status icons, 31 tests, seven models and 45 live documents. The largest model cell contained 65 words. These are the author's packaging and replay checks for this local version. The independent outgoing review and the owner's release decision have separate records.
