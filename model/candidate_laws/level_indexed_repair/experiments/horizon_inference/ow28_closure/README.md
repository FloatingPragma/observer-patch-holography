# A missed late signal returns after one ordinary grant

On complete Level 2, observer 585 issued five distinct native marks on five consecutive credits of its own clock. Observer 0 received the first four together at credit 2502. Its initial four-unit opening settled at 0's credit 2504. The fifth mark had already left 585 and had been received at 488. A single new grant at 0 let that same mark reach 0 at credit **2506** on the continuing bank.

This tests a necessary feature of a proposed permanent reception boundary. A particular paid event that can still reach 0 under the declared continuation was outside 0's earlier record but inside its later causal past. Neither the spatial extent of the component nor its triangulation changed.

## Two tickets locate the previously missed event

| Reading | Issue | Receipt |
|---|---|---|
| Original final mark | 585's door 2, ordinal 919, at its credit 2753 | 488 at its credit 2768 |
| First delivery at 0 | 7's door 2, ordinal 839, at its credit 2514 | 0 at its credit 2506 |

The source initially sent the other four marks at credits 2749–2752 through actual working doors. Observer 0 received all four on the same earlier ticket from 7, ordinal 838. Counting four marked bits would overstate how many arrivals 0 could resolve. The later grant added no marker and set no route. In the causal past of 0's newly delivered receipt, the original ticket from 585 to 488 is the **only** issue by 585 carrying the fifth mark. Three later payments by 585 cannot explain that delivery. An independent single-bit control armed only credit 2752, only 2753, or neither; these gave one pre-clearance detection, none and none respectively. [Registered continuation](LATE_PLAN.md) · [Paid marks before and after clearance](late.json.gz)

## Which source histories reached 0?

For each terminal receipt at 0, we traced every incoming ticket backwards to the issuing page at the payer and included each earlier local page. This gives the smallest set of local prefixes closed under paid ancestry. Each working register's opening precedes its own first issue. Its final receipt is a separate event. The counts below use *registers*, with two per working triangle.

| Complete level | All working registers whose opening reached 0 | Registers whose final receipt reached 0 | 0's own final credit |
|---|---:|---:|---:|
| 0 | 38 of 38 | 3 | 98 |
| 1 | 158 of 158 | 90 | 578 |
| 2 | 638 of 638 | 305 | 2504 |
| 3 | 2,550 of 2,550 | 1,196 | 1654 |
| 4 | 10,200 of 10,200 | 2,731 | 3429 |

At fixed Level 2, changing the initial hands changed the second count from 305 to 579. Increasing the ordinary opening stock from four to seven changed it to 254. All 638 opening registers were still represented. These are causal-ancestry counts obtained by comparing local journals offline. They do not say that one observer can identify every ancestor independently from a compact receipt. The archive also reports the boundaries at 0's own credits 1, 3 and halfway through each run. [Plan](PLAN.md) · [Source books and counts](books.json.gz)

## What follows for OW-28?

The last paid event an observer sees can be tested and can depend on its future resources. The existing [finite reception theorem](../README.md) also rules out permanent loss of an enduring same-component respondent for an indefinitely advancing ordinary marker clock. The five-tag train here establishes coalescence and subsequent delivery. A calibrated optical redshift, distance and causal horizon for a late composite observer remain open.

The [capacity check](ALPHABET.md) independently excludes one particular horizon decoder. A single primitive observer's entire ordinary public journal on the fixed cold programme cannot distinguish the required number of whole-screen messages. A composite observer or a different operational code is a different claim. The [vacuum theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean) gives Λ ≈ 1.0708 × 10⁻⁵² m⁻² at fixed Level 202 and P=1.631 **if** the calibrated whole screen has the proper area of the same de Sitter reception horizon. A held redshift–distance or drift reading must still test that physical identification. No value of Λ was fitted to the paid traffic.

Run `python3 -ISB check.py` for the journal and finite-bound checks. Run `python3 -IB measure.py` and `python3 -IB late.py` to regenerate the seven unfunded whole-screen openings and both marked follow-ups. These native replays need NumPy and the project's C compiler.
