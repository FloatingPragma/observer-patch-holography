# Local OpenWave research patch verification

**The six-file research patch applies cleanly after the M10.5 nomination, and both headless experiments return their historical results in a fresh OpenWave checkout.** It adds three proposed backlog tasks, links them to their replays, and places two standard-library Python scripts beside the other M10 research scripts. The combined change has 256 insertions in the M10 research directory. Its scope covers backlog preparation and previously completed development experiments. The Mamenas–Visser nomination is a separate prerequisite. [Research patch](upstream.patch) · [Preceding M10.5 patch](../../release/upstream.patch) · [Standing public OpenWave base](https://github.com/openwave-labs/openwave/tree/88bc21747808ac6acca23d35e8f2c2372a4906e5)

## Source and clean application

The public starting commit was `88bc21747808ac6acca23d35e8f2c2372a4906e5`. The earlier local M10.5 diff has SHA-256 `2110d39a2b1c54d9ce50c4dbb1f4a50dbc87401bf606d2f7223de530b4ea11aa`. Its test-only commit `990415a7dd0d778648997e9df25820debe464233` has tree `9b1a3e23ecc37898dbc1e52116a399ad5e1c5ba7`. The proposed subsequent diff is 18,218 bytes with SHA-256 `9f45ce562a2fd42bb0980957617b6ad16bcab43ba2ea7450fcae73c04ecf7816`. Applying it gives tree `7cabaf5b9da1e8167e3634a7f4a120b0801e3570`.

I generated the second patch from an explicit six-path index with `git diff --cached --binary --full-index HEAD`. A fresh, separate sparse clone started at the official commit with an empty change list. I checked and applied both patches in order, each with `git apply --index --check --whitespace=error-all` followed by `git apply --index --whitespace=error-all`. The first application reproduced the preceding tree exactly. The second matched the original author staging tree. Comparing the two trees found exactly the six paths listed below, all under `openwave/xperiments/m10_oph/research`. The official score table and canonical source declaration have identical Git blobs across this second change. The applied files passed `git diff --cached --check`, the task links resolved in the clone, and the three linked task files and two scripts matched their local release copies. The local checkout had zero unstaged or untracked changes after both replays.

| Reviewed file | SHA-256 of final contents |
| --- | --- |
| m10_roadmap.md | `ed5f8eb817a5d7d4453bca118d9122719c5190f981b22c72c3b4c7b64911dba9` |
| [M10.6 neutral product](tasks/m10_6_task_details.md) | `03e8e0bb11345c75d70695113cd0bdcee49ca606361a7f8c9197871c1ca01d78` |
| [M10.7 static work](tasks/m10_7_task_details.md) | `405e227c583ac3bd63d1fc0746faff3ecfe9867acba309345ebec81af265f5c9` |
| [M10.8 matter-wave dispersion](tasks/m10_8_task_details.md) | `50096edd0d74563313d7e36cf3a1668896a84657769964a9eff197d58f309030` |
| [Source and colour replay](scripts/m10_6_7_observers.py) | `2c2d0d60618e7e8a8f6984f51ff27dadb09d966d85eab0cf74d467d545745e6b` |
| [Matter-wave replay](scripts/m10_8_matter_wave.py) | `da1bbebb9f9fd318661938219d8601f615f9930bf8a4ed3095ed3d3725c62c84` |

## Outputs from the clean OpenWave tree

The native hot donor's survival on the twelfth opportunity is 1/4096 with fresh outlet stocks and 1/2 with one reused outlet. The two passive calibrated colour-store excesses both equal zero. All 30 ordered endpoint pairs in the added paid-link control have a minimum equal to their graph distance. On the separate observed eight-site matter-wave circuit the runner compiled 152 adjacent physical handoffs, with one-mark admission 0.062490941. The winding-one phase is 0.81602203 radians per logical period. Bypassing the wires produces 0.25000152. These small replays use exact counts or direct finite expectations. The full author studies retain both simulated laboratories’ independent samples. The scripts and backlog proposals are the only artifacts placed in the secondary research diff.

I used CPython 3.13.7 on arm64 with isolated imports, bytecode disabled, warnings treated as errors and no external Python packages. Wall times include Python startup and vary by machine. Every command exited zero. The patch checks took 14.8 ms and 13.5 ms for M10.5 and the research patch respectively; applying them took 18.1 ms and 20.0 ms. OpenWave's own checker reported one clean roadmap and three scoped tables. Its run took 20.4 ms.

| Entry point in research/scripts | First run | Repeat | SHA-256 of both complete stdout streams |
| --- | ---: | ---: | --- |
| m10_6_7_observers.py | 25.5 ms | 24.4 ms | `c23bcf32426a2362c7881ca4ba58d04b82d2b6f374548a0a98b45d953205ced5` |
| m10_8_matter_wave.py | 21.1 ms | 21.3 ms | `7ee92cfeced4b5f5081d69e76d1a7f50e41337411d956e46f3b559d0cdd85c81` |

From the root of the locally patched OpenWave clone, these commands reproduce the three executions:

~~~sh
python3 -I -B -W error dev_docs/utils/check_roadmaps.py openwave/xperiments/m10_oph/research/m10_roadmap.md
python3 -I -B -W error openwave/xperiments/m10_oph/research/scripts/m10_6_7_observers.py
python3 -I -B -W error openwave/xperiments/m10_oph/research/scripts/m10_8_matter_wave.py
~~~

Prepared and checked locally by the matter-wave research worker, Codex, 2026-11-29. I wrote the compact M10.8 replay and prepared this diff. A separate worker independently reviewed the physical row-30 source. Public decisions remain with OpenWave's maintainers. [Independent scientific review](../../row_30/native_record/CROSS_REVIEW.md)
