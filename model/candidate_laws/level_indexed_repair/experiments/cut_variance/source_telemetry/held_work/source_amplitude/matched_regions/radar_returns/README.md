# Which observers could compare a range from both ends?

During each balanced union survey, an observer can pay a marked question, another can receive it and send an answer, and the first can date its return. We asked which pairs could do this using the **existing** payments. On the four matched preparations of opening 1501, observers 4, 15 and 30 have five of the six possible directions. The missing reading is specific. Observer 15 could receive a question from 4 and get an answer back to 4. A question starting at 15 could not visit 4 and get back to 15 before the original survey ended. [Dated receipts and four matched preparations](returns.json) · [Survey and funding](../../boundary_survey/README.md)

**2a · A return on one observer’s clock.** In all four preparations the same identified payment from 1 starts this route. Each interior home issues its next payment immediately after the matching receipt in its own survey journal.

    1 → 4 → 15 → 30 → 15 → 28 → 15 → 4 → 1

The eight transfers from 1 back to 1 span one credit of observer 1. Observer 4 dates its own six-transfer return from credit 1898 to 1899. The two transfers from 15 to 30 and back span credits 1855 to 1856 on 15’s clock. All three durations are directly recoverable from the bilateral tickets. Their equality is a control for interpreting elapsed credits as lengths. The words record locally forwarded payments. A distance interpretation requires a calibrated propagation and handling rule.

**2b · What the survey could carry.** The reader allows a home to retain a mark through arbitrarily many subsequent entries and to forward it on any later paid ticket. A possible directed return from A via B needs, in causal order, an issue at A, a receipt at B, a later issue at B and a receipt back at A. We use only each home’s journal order and the links between the two ends of its payments. This gives an upper bound for experiments that tag the existing tickets while preserving the original transfers. It can certify a missing return. A possible return needs a witnessed transmission or a forward-propagation rule to show observers actually shared the answer. Different directed comparisons are individually possible on the specified payments. Performing them together may require extra label capacity.

| Opening | Triples permitting at least one caller per side, across its 16 placements | Triples permitting a caller at both ends of all three sides |
|---|---:|---:|
| 1499 | 46–474 | 0 |
| 1500 | 52–128 | 0 |
| 1501 | 99–127 | 0 |

Each sweep includes 67 participating journal owners, counting the sponsors and receivers outside the region. The independent reader checks all 47,905 triples in each of the 48 sweeps. Three observers with dated questions and replies in all six directions pass the synthetic positive control, even after reversing the storage order of the entries. Two questions paid to a common silent recipient give zero returns.

**The remaining measurement.** A [follow-up on the same four preparations](../closing_return/README.md) funds 15’s question and identifies 4’s reply, completing the six-direction causal feasibility test. A three-sided survey with a caller at only one end of each side is already causally possible in many triples. Calibrated transfer time, three positive sides, independently checked clock conversions and attachment of the resulting triangle to the physical face are separate measurements. The finite [three-observer clock consistency test](../../../../../../source_cone_geometry/pulse_diamond/area_test/volume_matching/paid_cut/echo_geometry/README.md) describes how a held reverse duration can check the conversions.

Run `python3 -I -S -B read_returns.py` here to reproduce the [full survey audit](read_returns.py).
