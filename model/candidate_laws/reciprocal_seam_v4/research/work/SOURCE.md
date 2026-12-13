# Can every double pay nine when it opens?

**No.** On the Level 3 bridge from 1049 to 726, every sharp preparation preserving the three small-side loads requires at least **21**. This conclusion assumes that all charge on that side is carried by those three stocks and that the outward readings balance it. The archive records changes against a prepared reference. It contains no absolute starting field or reserve on this link.

[Replay](source_check.py) · [Independent checks](test_source_check.py) · [Payment rule](rule.py) · [Archive reference](../../../reciprocal_seam/RUNS.md#reading-a-charge-transfer)

## The smallest comparison

Give the double nine units of 1/18 each. Before opening, let the vacancy owner report f outwards in thirds and ask its peer to verify −f. The two strict outcomes leave f or f−3 with equal probability. Each occurs on both private collar values. A credit b leaves b or b + 6f − 9 in the reserve. Funding both outcomes requires

    b ≥ max(0, 9 − 6f).

Thus nine works exactly when f ≥ 0. Dropping an expensive outcome changes the original service. The tested rule refuses the whole opening when either outcome cannot be paid.

The first primary comparison at 726 and 1049 has priority 9. Cutting that enrolled link isolates 726, 727 and 732, with home loads vacancy, single and double. On fresh balanced copies they can sum their outward readings. Internal links cancel. No circulation can change the only link across this cut. The single contributes +1, 0 or −3 and the double contributes −3.

| Charge at 727 | Inferred f at 726 | Transfer outcome f−3 | Minimum credit |
|---:|---:|---:|---:|
| +1 | −2 | −5 | 21 |
| 0 | −3 | −6 | 27 |
| −3 | −6 | −9 | 45 |

The archived shot gives the middle charge and changes −3 at 726 and +3 at 1049. Keeping these three starting charges on a balanced copy requires 27 for the transfer, with 27 left on the other outcome. The other double at 732 is still unopened. Even pooling its proposed nine with the first nine would miss the least requirement. An extra charge inside this cut, a different enrolment or an independently funded work transfer changes the test.

## Scope and controls

The replay checks every strict opening in the four deposited complete spheres of release `20261203-electric-seams-v1`, seed `2026120113`. It reads both endpoints and includes isolated owners. The largest connected component contains every strict opening in each run.

| Level | Sum of archived initial charges on largest component | All strict | On bridges | Nine covers both arms on balanced copies retaining the small-side charges |
|---|---:|---:|---:|---:|
| 1 | −46 | 3 | 0 | — |
| 2 | −182 | 20 | 0 | — |
| 3 | −637 | 61 | 4 | 3 |
| 4 | −2333 | 218 | 8 | 8 |

On each largest component make a **new preparation**. Preserve loads and every charge on the smaller sides. Away from those sides replace enough negative singles by colours to cover multiples of four of the deficit, then replace neutral singles by colours for the remainder. The code verifies the resulting integer field using a spanning tree. It assumes no return through disconnected components. For each cut in turn it also varies every small-side single charge and checks balance again. Nine always suffices on nine bridges. Its success depends on the single at 16 for Level 3's 403–400 and at 3670 for Level 4's 3665–3676. It always fails on 1049–726. The test prices each service on its own preparation, without borrowing from earlier repairs.

On the other 290 openings a circulation can shift f while preserving all outward sums. Their archived charges alone give no verdict. In particular the Level 1 launch on 16–12 uses a supplied vacancy at 16, where the archived load was one. For fractional starting values the inequality still holds algebraically. The integer implementation rejects them. These tests establish a necessary source budget on the stated domain. They provide no mechanism supplying it.

[Manifest and archive SHA-256 values](source_check.py#L16) are pinned for all four levels. The decisive Level 3 manifest has SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Run from the research root. Omit `--mounted` to use the deposited sphere archives alone.

    m=model.candidate_laws.reciprocal_seam_v4.research.work
    .venv/bin/python -B -W error -m "$m.source_check" --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_source_check"
