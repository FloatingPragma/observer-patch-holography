# Can a job bill predict the shift of a rhythm?

**2a and 2b · P distinguishes two candidate calibrations.** On both [Level 202 placements](../README.md), eight units at the middle of either branch save P three jobs' worth of funding. Eight at its leaf save one. Those prices predict what P will see on a separate eight-question probe. The two calibrations that fit the ordinary fast step disagree by half a cycle on a one-unit intervention. All 16 odd comparisons select the same one.

[Predictions before these native releases](PLAN.md) · [Records](records.json.gz) · [Independent replay](read.py)

## Two measurements

Call S and X the middle A and leaf B of the slow branch, and F and Y those of the fast branch. P counts payments from H. The trigger is the end of the intake group containing the indicated H payment. P is 662994 or 1728332. H is 662999 or 1728345 respectively. All preparations use the [original stocks and door orders](../PLAN.md).

* **Price.** On separate copies at intake 16, hold everyone except A and B. Let them pay all excess. Give either station eight individual units, clearing the pair each time. Freeze the pair. Have P pay its neighbours 360 times, buying a fresh unit only when necessary. Compare the total purchases with the same procedure omitting the eight grants. The buyer uses no timing information. The savings per eight units are 3 at A and 1 at B on both branches, at both placements. With four units, A saves one more job than B.
* **Phase.** In the original release, after intake 16 give a single pulse to A or B and let settlement continue ordinarily. At intake 32 or 33 use a fresh copy, hold the exterior, clear the pair and offer A eight successive units as above. For each offer P records whether it receives a payment during clearance. Compare this eight-bit answer with the one obtained before the pulse at 16. A left rotation by one position counts as +1. Only the eight answers enter this comparison. Each word contains three ones, so all eight rotations differ. No sender label, pulse size, bill, hand or live history enters the rotation reader.

The holds, copies, grouping of offers and grants are supplied laboratory controls. Silence is read at the end of a completed clearance. Tests on separate copies do not disturb the ordinary records. The two measurements use different summaries of the same payment mechanism. The reference word can be read on the eight-A price copy.

## The prediction

Write `w = (3 qA + qB) / 8` jobs for the linear price of a pulse using the two measured eight-unit savings. This is a block rate. Individual bills are integral and need not equal that rate times the dose. For an additive calibration in cycles, suppose the shift is `m w` modulo one. A fast step admits two A units and advances by two eighths. This gives `6 m = 2 mod 8`, allowing integer multipliers 3 and 7 (equivalently −1). The two give identical predictions for the older even pulses.

| Pulse | 3w in eighths | −w in eighths | P at intake 32 |
|---|---:|---:|---:|
| None | 0 | 0 | 0 |
| One A | 1 | 5 | 1 |
| One B | 3 | 7 | 3 |
| Two F | 2 | 2 | 2 |
| Two Y | 6 | 6 | 6 |
| Four A or four B | 4 | 4 | 4 |

The 16 ordinary intakes from 16 to 32 add whole cycles. Intake 33 advances every reading by one more position on the slow branch or two on the fast branch. **All 48 comparisons pass.** This includes 16 comparisons on one-unit interventions, two cuts on each of eight releases. These are exact repeatable comparisons, with no statistical independence assumed. The slow ordinary step also separates the two multipliers if that reading is available.

For example, on the first fast branch the reference answer is `00100101`. At 32 after one F the answer is `01001010`. One Y gives `00101001`. The fast payments to P in unprobed groups 25–88 alone **cannot** distinguish one F from four F, or one Y from two Y, on either placement. The probe separates these histories. Conversely, either four-unit pulse shifts the ordinary pattern by half a period, despite the one-job difference between their four-unit bills.

## Why this works

On an isolated pair, clearing after each offer gives the same final doors as clearing a batch. Two legal payments at distinct stations commute and remain legal in either order. Clearing terminates since an infinite sequence would make infinitely many payments outside the pair from a finite supply. Thus one can clear in any legal order. Three extra units at A allow a complete turn there, sending one to B and two outside. The local effect on the cleared pair equals one B offer. The replay verifies that eight A offers return both doors to their starting positions after the initial clearance. This check matters for the choice of preparation.

For complete turns numbered a at A and b at B, balance gives `3a − b = qA` and `3b − a = qB`. Only A pays P, once per turn. Eight A or B offers therefore fund three or one P jobs. On this orbit the probe shifts by `qA + 3 qB = 3(3 qA + qB) mod 8`. A probe made of A offers fixes its own orientation. The live tests check whether a pulse at either end survives intervening ordinary activity with that predicted shift.

The result links a measured exchange rate to a relative phase of the **payment pattern**. It establishes neither quantum interference nor a second clock independent of that pattern. Equal phase can have different job yield. Identifying these jobs with excitation energy, or assigning proper time to H contacts, still requires a separate physical premise.

## Replay

Run `python3 -IBS read.py` here. It checks the archived digest, replays all 22 settlements and all test copies, compares the six previous releases with [their records](../books.json.gz), and returns `(22, 20, 48, (3, 1), 3)` for releases, bills, phase checks, savings and multiplier. Run `python3 -IBu acquire.py` in the [native environment](../README.md#replay) to regenerate and compare the records including reversed frontier enumeration. The decompressed SHA-256 is `dcb426629e9f56b076f13e43df2b4ca205030bc8e9c7c30e552460449d3f6eca`.
