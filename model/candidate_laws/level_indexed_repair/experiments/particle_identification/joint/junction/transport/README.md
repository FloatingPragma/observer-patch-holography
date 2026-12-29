# Can a single surplus carry a parked target's entire signed reading?

The [general transfer bound](reach/README.md) also covers a sign stored in the door or supplied by two grants at a vacancy. On this calibration at most three distinct stations can hold the full sign and sole payable unit in sequence.

On each of the 36 calibrated signed stations S, compare a resting resident with a vacant S. Give each preparation one identical trigger at S. The vacant arm now has one resident and clears. The full arm has one extra immediately payable unit at S and the full local signed difference `q(S)`. No distinct working station ever has **both** that one additional unit and the entire signed difference. The [contact count proof](BALANCE.md) covers every length. The first 14 payments below give an independent check. [Measured work displacement](../TARGET.md) · [Calibration of the 36 signed stations](../../../charge/README.md)

**The comparison.** The two preparations share every other resident and ready door. There is one moving surplus after the trigger. There is no other differential supply, later admission, or other moving payment in either arm. A forwarding site needs one parked resident in both preparations. A previously empty site can instead catch the difference and end the run. Each first door is freely chosen before release. Revisits use the next cyclic door, and each actual payment has the same native recipient weight in both reconstructions. The starting cut can also be realized by a common direct grant at S. These are finite deductions from the task-price and signed-inventory rules. [Calibrated payment rule](../../../charge/transfer/README.md)

After a payment u → v the one-unit difference is at v. Its signed reading grows by `q(v)`, and u's falls by the same amount modulo three. To count a complete transfer at W, every other site must read zero and W must read `q(S)`. A first arrival at W can be tested with either a vacant W, which stops the work there, or a preloaded W, which permits another payment. Testing the longer forwarding path includes the shorter stopped comparison through its last receipt.

**Fourteen payments.** The search checks 9,065,110 prefixes ending at working stations, including the 36 openings. Another 24,429 prefixes end at an absorbing collector. It covers every source, initial ready door and relevant choice of passive forwarding residents within that many payments on the physical Level 202 chart. As a positive detector control, there are 42 two-payment paths S → J → W on which the new W does read the original sign with the extra unit. On each one the full ledger is S: q, J: −q, W: q. Local agreement at W therefore has a different prediction from transfer of the whole signed reading.

**Three sources at every length.** Each neighbour of a signed S has zero weight. Departures from S cannot change its local sign; every new receipt there adds `q(S)`. Erasing the initial reading requires two returns modulo three. To proceed to any distinct W thereafter, S must have paid at least three times. Its cyclic door order uses every door within those first three payments. At the following sources one door leads to a true absorbing collector, terminating the only mobile surplus. The collector has zero weight and cannot acquire the original signed difference on that payment.

| Signed source | Adjacent collector |
| ---: | ---: |
| 32676932 | 32677315 |
| 33358340 | 33358365 |
| 33360932 | 33360935 |

The [separate two-receipt comparison at U](../../rest_transfer/README.md) funds both S and X. Its paired receiver cuts establish a positive joint reading outside the single-surplus hypothesis examined here. At clearance the [same exclusion](BALANCE.md) applies even with several grants in common.

Run `python3 -IBS check.py` in this directory with Python 3.11+ and its standard library. The reader recovers the ternary weights from the calibration archive and verifies the physical contacts, collectors and two-payment controls. It enumerates all eligible first doors and enforces their cyclic order on later visits. No simulator clock or pattern of donor identities enters the criterion.

Run `python3 -IBS all_lengths.py` for the general exclusion on this chart. Changing one opening door at a neutral station gives a [positive comparison](handoff/README.md).
