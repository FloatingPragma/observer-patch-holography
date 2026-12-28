# Nearby observers see the same flight, while distant observers distinguish the sources

At credit **79**, observer 24 received ticket **20** on side 0 from observer 33. On two releases every local record within two working contacts of 24 agreed through that receipt. Yet a team at least three contacts away inferred **odd** for a release at 12 and **even** for one at 35. The exterior team could withhold both candidate donors’ notebooks. Its 13 and 18 counted payments gave the parities. Observer 28, for example, recorded ticket 20 from 35 on side 2 at its own credit 78 only in the second preparation. This is a native reading of source history at a cut where the released unit is still moving. [Matched books and exterior payments](matches.json) · [Calibrated parity readings](readings.json)

## 2a and 2b · Which records can the observers use?

We returned to the 37 independently funded flights from complete Level 0 opening 1597. In each flight one unit is in motion and the other holdings are parked. Identify a cut by the receipt at the named centre. Working issues have matched receipts and the unique surplus orders the transfers leading to that receipt. Within the two-contact region compare **every** enrolled site's entire archived notebook through the cut, including its opening, issue and receipt addresses, ordinal, payload, available page and clock reports. Exclude donors inside that region. The distance here counts working contacts in the calibrated roster. It does not assign a physical length or assume synchronised clocks. [Source archive](../../../downstream/README.md) · [Full equality check](matches.py)

The exterior comparison uses paid door changes in this same causal prefix relative to the known opening. It can be reconstructed later from matched records. Associating each reading with the identified flight and its cut is part of the preparation. The result supplies neither an instantaneous remote reading nor a universal clock. In the 24 example the surplus is at 24 in both cases. No decision from the interior books alone can distinguish the two source parities on these preparations.

## Why the exterior count works

Choose an additive binary calibration of the [signed source meter](../../../local_service/screening/neutral_field/probe/fixed_sites/blind_meter/SIGNED.md). For a payment from *u* to *v*, the changed ready door at *u* contributes *q(u) − q(v)* to the parity of the retained record. A surplus at *v* contributes *q(v)*. Along the paid chain, the sum of all door changes plus the current surplus parity equals the original donor parity. Both the source balance and the local counter advance are independently checked on the actual journals. Once the causal prefix is identified, computing its parity uses neither the source address nor the grant log.

The four reference grants leave 64 binary calibrations. On the known chart, exactly five (calibration, receiver) pairs have the following property: a payment from any site within two contacts of the receiver changes its local offset by zero, whatever door it takes. We enrolled every such pair. The sum can then use only sites at least three contacts away and the known stock coefficient of the receiver. A nonzero edge term may be counted from either endpoint. If the issuer is withheld, a working recipient's own recorded side and ticket can suffice. This last step must be checked for every nonzero directed side; collection has no receiving book. [Selection on the chart and source-blind calculation](read.py)

| Receiver | Binary calibration mask | Did opposite donor parities ever give identical nearby books in the archive? |
| ---: | ---: | --- |
| 1 | 21 | Yes |
| 33 | 22 | Yes, even with both donor books withheld from exterior scoring |
| 24 | 94 | Yes, even with both donor books withheld from exterior scoring |
| 20 | 308 | Yes; for donors 15 and 28 the only differing odd ticket joins the two donors |
| 11 | 380 | No such match among the 12 eligible receipts |

At 33, the two preparations also share the local receipt from 20 on side 1, ticket 28, at credit 55. The independent exterior counters score **10 versus 19** odd-contribution payments in the two causal prefixes, including a corresponding receipt at 35 from 22 in the latter case. At 20, retaining the exterior donor records permits reading the contrast but withholding both removes the only differing odd ticket from this count. Including that negative control specifies when a third party can make the comparison. [All five comparisons](matches.json)

The conservation rule also recovers the source parity at all 154 enrolled non-donor centre receipts on the archived opening and 769 per receiving priority on four further openings. The full nearby-book equality search used the richer 1597 archive; the further releases check the paid-side forecast. The five calibrations were selected by a finite search of the contact geometry. None was chosen by a separate electrical standard.

**Implication for particle identification.** On the witnessed preparations, a source parity can remain decidable well away from the moving surplus even when all information retained near it agrees. This excludes identifying that parity with a property that nearby observers could read from these notebooks at every passage. A distributed gauge measurement or a different coupling to the same excitation remains a physical possibility. [One-unit round trip](../README.md) · [Independent capture and replacement](../../../particle_identification/fresh_capture/README.md)

Run `python3 -IBS read.py` for the exterior forecasts and `python3 -IBS matches.py` for the local equality and third-party controls.
