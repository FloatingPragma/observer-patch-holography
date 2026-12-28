# Six marked payments illuminate three mutually unordered receipts

A payment from 434 reached **two of the three enrolled receivers on source placement 10 and one on placement 11**. Observer 444 still received its expected boundary payment from 381 at personal entry 4098, credit 2048. What changed was the mark on that payment. The preceding emission from the same door reached 444 on both placements.

## What each receiver records

**2a · Illumination.** On the original bounded Level 202 opening 1501, observer 434 made seven payments in the eleven-plus-ten probe. Six have the same issue ticket, issuer clock and first-payee clock on both source placements. Enroll all six. The entry and credit of 434's remaining payment differ, excluding it from the matched bundle. Each enrolled emission was actually made and received. Its mark reaches the control receiver 66 on pulse 9 on both preparations. Subsequent copying can produce several detections from one launch. [Launch dates and hit matrix](records.json)

| 434's marked issue (door, ordinal) | Positive boundary receivers on 10 | Positive boundary receivers on 11 |
|---|---|---|
| 0, 688 | 312, 444, 724 | 312, 444, 724 |
| 0, 689 | 312, 444, 724 | 312, 444, 724 |
| 0, 690 | 312 | 312 |
| 1, 688 | 312, 444, 724 | 312, 444, 724 |
| **1, 689** | **312, 444** | **312** |
| 2, 689 | 312, 444, 724 | 312, 444, 724 |

**2b · Aperture.** The three detector events are the [previously proved common cross-section](../../../README.md), selected by the order of the 596 tickets before examining which emissions light them. Each receiver reads its own specified incoming ticket. Its final yes/no at that event cannot be carried forward to either other enrolled event on the same cut. Histories may share earlier carriers. Judge each mark again using any earlier incoming receipt at that receiver through the boundary. This gives precisely the same table. All three sites light up on both placements. The number of accepted emission–receiver pairs falls from 15 of 18 to 14 of 18.

**Controls.** At 434, the changed mark was issued at entry 4131, credit 2064; 503 first received it at entry 4166, credit 2082 on both arms. At 444, the earlier same-door mark is a positive control on the same receipt used for the later one. At 312 the later mark remains visible. The native [simultaneous two-train exposure](../pulse_intervals/README.md) labels five of the six emissions together, including both of these; reversing the code assignments preserves their identified pattern. On 444’s single boundary receipt the five-bit word goes from 27 to 11, and a second coding exchanges the bit assignments. A separate combined source-report and probe exposure gives 312 both same-door marks and 434’s positive, placement-specific report on its own boundary receipt (codes 11 and 19). The sixth matched emission has its own archived native trial. Blank exposures yield no hits. [Frozen plan](PLAN.md) · [Underlying single-emission controls](../README.md)

## What follows without knowing the sizes of the apertures?

Assign each emission a fixed positive weight $f_t$ and each receiver a fixed positive weight $a_h$. Count a hit once at the receiver regardless of the number of copies. Exactly one cell differs, so the weighted count on 10 exceeds that on 11 by **$f_{(434,1,689)}a_{444}$** for every such choice. A model that changes the output just by multiplying each row and column by a nonnegative gain also fails: in the two same-door rows and columns 312 and 444, three positive cells survive and the fourth vanishes. Extinguishing that row or column would remove a surviving positive.

This is a source-dependent illumination reading on the same ordered boundary. Interpreting it as physical transverse area needs independent information on the widths and directions probed, detector acceptance, emitted flux and transmission along the routes. The native forward order predicts the hits with the same receivers on both placements. The table alone cannot separate an area change from a change in which payments carry a mark. The experiment uses three distinct receiver events and separately identifiable launches; no assumption of statistically independent light rays enters.

Run `python3 -I -S -B read.py` here for the standard-library check against the archived native journals. [Reader](read.py)

The [two pulse observers](return_report/README.md) receive an explicit yes or no about the lost hit alongside 434’s source report. Under the [binary entropy and fixed-volume assumptions](../../../../regional_algebra/local_access/README.md), a positive multiple of the weighted count has the wrong sign for area. The sign test uses those assumptions. It leaves open a change in routing at constant physical area.
