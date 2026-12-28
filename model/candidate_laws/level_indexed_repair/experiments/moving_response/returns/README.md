# One free unit returns and leaves two opposite readings

At credit 77, observer 26 sent a unit to 37. Observer 37 received it at credit 53 and paid it straight back. At credit 78, observer 26 held the same single surplus as before the exchange. Both stations had recovered their original holdings. Their local contributions to the signed modulo-six meter had nevertheless changed by **−1 at 26 and +1 at 37**. There was one released unit throughout. Two opposite readings in nearby notebooks can therefore result from the passage of one excitation. [Local tickets](readings.json) · [Calibrating the signed meter](../../local_service/screening/neutral_field/probe/fixed_sites/blind_meter/SIGNED.md)

## 1, 2a and 2b · What the two observers compared

The two consecutive payments were the 25th and 26th of a free flight from donor 0 on complete Level 0 opening 1597. Station 26 paid door 1, its 27th payment on that door. Station 37 returned on door 2, its 19th on that door. Each issue has its matching receipt. The single funding and the absence of new grants mean there is exactly one spendable unit at each cut through its flight. All other holdings are parked. Local credits order these observations; the round trip takes one incoming credit at 26. [Archived flight and native records](../../downstream/README.md) · [What a single receiver could read](../README.md)

The calibration assigns a signed value *q(u)* to one grant at station *u*. On these same openings we measured that value independently by allowing a release at the proposed donor to clear and pooling the changes in paid door positions. In the selected modulo-six meter a grant at 26 gives −1 and one at 37 gives zero. Define a station's local contribution as its holdings times its calibrated value, plus an offset read from its next paid side. When *u* pays *v*, its door offset changes by *q(u) − q(v)*. The three changes sum to zero in one turn. In an immediate return the original holdings at both sites are restored. Their changes are exactly *q(u) − q(v)* and *q(v) − q(u)*. No distant contribution changes during the round trip. Giving both sites equal weights predicts two zeros and occurs on the control contact 16–27 in the archive. [Domain and exact side checks](read.py) · [Paid-side conservation theorem](../../local_service/screening/neutral_field/probe/fixed_sites/blind_meter/Scan.lean)

Even choosing a different parity standard cannot keep the extra stock odd at both ends of the 26–37 flight. Every one of the 64 grounded binary calibrations that is odd on the four reference donors makes 26 and 30 odd. Station 37's doors lead to 26, 30 and the grounded collector. The full-turn equation makes its weight even. Thus the parity assigned to the *extra stock alone* changes at a witnessed handoff in every candidate calibration. Including the changed door offsets conserves the total. This directly tests what those calibrations would read if a freely moving bare stock unit carried them. [Independent electrical standards and remaining premise](../../particle_identification/charge/CLASSIFICATION.md)

## Fresh releases

We then prepared four whole-sphere openings, both receiving priorities and a separate single-unit release at every working donor. We checked the acquired books against both endpoints of every working transfer and verified each donor's signed calibration at collection. The table counts all immediate returns excluding those at the donor. Every counted return is classified, including those with zero change on the selected meter. The two priorities gave identical counts within each seed. Returns within a flight and repeated paths from one opening can share local records.

| Opening | Enrolled returns per priority | Both offsets change parity in all 64 calibrations | Zero change on the selected signed meter |
| --- | ---: | ---: | ---: |
| 6260 | 369 | 26 (30–37) | 51 |
| 6261 | 96 | 4 (26–37) | 22 |
| 6262 | 148 | 12 (28–35) | 57 |
| 6263 | 495 | 43 (22–35 or 26–37) | 148 |

There were **85 calibration-independent parity reversals in 1,108 returns** per priority across the four seeds. On the earlier 1597 opening, 21 of 323 returns had this property. All 21 occurred on the 26–37 contact. The selected signed reading changed on 279 of the 323 returns. These are exposure counts on the specified preparations. [Plan and inclusion rule](PLAN.md) · [Fresh books](books.json.gz) · [Decoded measurements](readings.json)

**OW-01, OW-04 and pair identification.** The same localized excitation can be followed while the native signed response is redistributed between its current holding and the record it leaves. A freely carried electric charge would need an independent reading that follows that excitation on both legs, or a proved description of how a specified surrounding set of records accompanies it. Two opposite door readings alone cannot certify pair creation or two independently separable products. This test leaves the proved stability of the single flight intact. On two released flights the entire two-contact neighbourhood of the same receiver agrees, while a team outside it can reconstruct opposite source parities even after withholding both donors' books. [Local equality and third-party measurement](exterior/README.md) · [Scorecard](../../../SCORECARD.md#openwave-standing)

Run `python3 -IBS read.py` to check the archived and held comparisons. Run `python3 -IB acquire.py` with the reference simulator dependencies to regenerate the 304 fresh releases. [Native acquisition](acquire.py)
