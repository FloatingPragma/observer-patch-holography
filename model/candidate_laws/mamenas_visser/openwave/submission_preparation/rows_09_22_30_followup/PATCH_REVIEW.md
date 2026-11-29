# Verification of the historical follow-up patch for M10.6–M10.8

**The five-path patch applies cleanly after the two existing proposal patches.** It appends one historical reading link to each proposed task and adds one findings note and one author-run Python experiment under M10 research. The provisional task numbers, roadmap, canonical source registration and model cells have identical Git blobs before and after the follow-up. The compact experiment reproduces the donor-only cold control, the coherent centre-phase control and the original-start polarization front from native cell coordinates. [Patch](platform.patch) · [Findings](platform/findings/m10_6_8_observer_followup.md) · [Executable](platform/scripts/m10_6_8_observer_followup.py)

## Patch sequence and identity

A fresh sparse clone from the read-only official GitHub origin started at OpenWave commit `88bc21747808ac6acca23d35e8f2c2372a4906e5` with a clean index. The sparse paths were the M10 research directory and OpenWave’s roadmap checker. I applied each patch with `git apply --index --whitespace=error-all` after the corresponding `--check`. Each calculated Git tree exactly matched the author’s previous stage. [Official baseline](https://github.com/openwave-labs/openwave/tree/88bc21747808ac6acca23d35e8f2c2372a4906e5)

| Locally applied material, in order | SHA-256 of patch | Resulting Git tree |
| --- | --- | --- |
| [M10.5 nomination](../../release/upstream.patch) | `2110d39a2b1c54d9ce50c4dbb1f4a50dbc87401bf606d2f7223de530b4ea11aa` | `9b1a3e23ecc37898dbc1e52116a399ad5e1c5ba7` |
| [Proposed M10.6–M10.8 tasks](../rows_09_22_30/upstream.patch) | `9f45ce562a2fd42bb0980957617b6ad16bcab43ba2ea7450fcae73c04ecf7816` | `7cabaf5b9da1e8167e3634a7f4a120b0801e3570` |
| [Historical follow-up](platform.patch) | `dc969ef30a8100ef3aaadaa9927a9e63d5683ba09b70845e8c1c68e4aa1ff9de` | `33ea3ea3ce6bc2dc14a4a5263ca3c2908505fcc4` |

The follow-up was generated with `git diff --cached --binary --full-index HEAD` from local stacked commit `c011f1b634ef2c3281d7515479f7362d9e4f7bea`. It contains 14,593 bytes and 157 inserted lines. The clean reproduction passed `git diff --cached --check`, the complete five-path whitelist and all relative-link checks. The findings and script matched the copied release files byte-for-byte. The workspace had zero unstaged and untracked paths after both runs.

| Final path under openwave/xperiments/m10_oph/research | SHA-256 |
| --- | --- |
| findings/m10_6_8_observer_followup.md | `4edd6088ae4e208c7d5ca4dcca393a4de9879ee79273db0bb91201b07fcf1c66` |
| scripts/m10_6_8_observer_followup.py | `23ee7eb39fc365bc45cd4ab993e8c232b2cd36aac27f9eb77fe94b9090d6ecdd` |
| tasks/m10_6_task_details.md | `6ed9434cf988a8ceca3bbdd254139a53c811aad8a536ad595fc38a5ab0cca4e4` |
| tasks/m10_7_task_details.md | `6235528f2fbac338e0e24af4e0555415b2fbc7df8e954baf979e222be99630d3` |
| tasks/m10_8_task_details.md | `484df02fed33c0a5f9979f2d83734b8ec41e0a6b15f24e64a5532637a2bafbac` |

## Independent finite checks and platform execution

The executable constructs the 30 native seams from their 12 Cartesian coordinates. It reads the rest gap as 0.880436706 radians. On five and eight positions it enumerates all original local SWAP sign words on hot and cold donors. Resolving the emission address gives probabilities 1/5 and 1/8 for the selected recoil sum; a coherent return gives unity on its enrolled hot sample. The cold donor passes the donor census with probabilities 1/16 and 1/128 but produces zero excited collectors. On the marked colour contact, positive and negative centre twists give the identical four joint probabilities 1/4. A coherent input resolves them at 0.066987298 and 0.933012702 on the Y plate, while an incoherent mixture returns 1/2. The three earliest polarization probabilities at the named cell receivers reproduce the archived original-start values to its displayed rounding, including 0.0000014281857 at three offers. The disabled-turn control gives zero. These checks cover the three compact finite experiments. The whole-board time, statistical and continuation results in the note have their own separate raw packets and reviews. [Recoil audit](../../row_09/recoil_endpoint/CROSS_REVIEW.md) · [Colour results](../../row_22/native_twist/README.md) · [Polarization audit](../../row_30/polarized_front/CROSS_REVIEW.md) · [Full formation schedule audit](../../row_30/autonomous_modes/CROSS_REVIEW.md)

The isolated CPython 3.13.7 runs used `-I -B -W error`. All three script outputs were byte-identical on the repeat. The first execution of the new script took 0.323 seconds and the second took 0.140 seconds. Checking and applying the follow-up patch took 0.150 and 0.090 seconds. OpenWave's own checker passed in 0.305 seconds with one clean roadmap and three scoped tables. Elapsed times include interpreter startup and current system load.

| Headless entry point | Complete stdout SHA-256 |
| --- | --- |
| m10_6_7_observers.py | `c23bcf32426a2362c7881ca4ba58d04b82d2b6f374548a0a98b45d953205ced5` |
| m10_8_matter_wave.py | `7ee92cfeced4b5f5081d69e76d1a7f50e41337411d956e46f3b559d0cdd85c81` |
| m10_6_8_observer_followup.py | `480ef2687941132124fd91b449c6124c68c17183c1bd8d0915ea18778856d1d1` |

From the locally patched OpenWave root:

~~~sh
python3 -I -B -W error dev_docs/utils/check_roadmaps.py openwave/xperiments/m10_oph/research/m10_roadmap.md
python3 -I -B -W error openwave/xperiments/m10_oph/research/scripts/m10_6_8_observer_followup.py
~~~

Prepared and checked locally by the matter-wave research worker, Codex, 2026-11-29. I authored this headless reproduction and independently audited the polarized-front study. Upstream review and any scientific grade belong to the maintainers.
