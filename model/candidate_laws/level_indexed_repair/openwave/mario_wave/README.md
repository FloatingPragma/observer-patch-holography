# Two receivers recover the first paid door

On a complete Level 1 sphere, observer 2 can start by paying through any of three doors. Long after release, **two ordinary receipts tell 7 and 17 which door it used**. Their answer predicts which receiver will hear from 2 when it receives one more unit after settlement. Much earlier, those same books leave the sign of a proposed wave amplitude unresolved. [Observer books](books.json.gz) · [Independent check](check.py)

## 2a · A door that can be read again

Use placement 1, seed 1477, four units per working register and the usual five labels. Change only 2’s opening door. Once released, no site receives new funds or a service instruction before clearance. At its own credit 368, observer 7 asks whether the payer was 2. At its own credit 392, observer 17 asks whether the payer was 22. The pair was identified on the ordinary-priority panel. It also distinguishes the three preparations when every receiver reverses its priority. Both payers carry the same five-bit payload, 31.

| First door in 2’s book | Payers at 7 and 17 | Payers with reversed priority | Predicted and observed query receiver |
|---|---|---|---|
| 0 | 2, 22 | 2, 22 | 41 at credit 574 |
| 1 | 2, 32 | 2, 0 | 7 at credit 583 |
| 2 | 4, 22 | 0, 22 | 13 at credit 573 |

The identifying comparison is external to the two receivers. It requires one of these three preparations on this opening. To check the prediction, enrol one new payment after clearance by giving 2 one unit. Stop at its first issue and match that word to the receiving observer's word. The three bordering receivers can independently count **582 prior payments** from 2. The cyclic door rule advances once per payment, so 194 full turns restore the original first door. This explains the query without a synchronization of the receivers’ clocks. It does not predict at which of their earlier credits the two distinguishing marks appear.

A separate control starts every working register with three units and reverses priority. The bordering receivers count 391 payments from 2, one more than a multiple of three. Its next query now reaches 7, 13 or 41 respectively, one door past the original. A permanent preference for the opening door fails. This control tests the cyclic prediction from the first door and payment count. The two-credit decoder was calibrated at stock four. [Nine native releases and queries](acquire.py)

## 2a · When can the receivers hear the proposed wave?

Mario Poneder’s **Signed Returns** experiment places a signed number on some payments. The first paid door supplies an opening number after converting doors 0, 1 and 2 to −1, 0 and +1. Remembering successive differences between reported numbers produces a reversible classical wave on complete comparisons. Overwriting the differences gives another response on the same ordinary payments. We ran both versions on the six stock-four openings. Every ordinary notebook in either run matches its corresponding reference-law notebook to settlement. [Signed operation](../../../signed_returns/service.py) · [Wave implication](../../../signed_returns/FIELD.md) · [First-door calibration](../../../signed_returns/RESPONSE.md)

At the fourth report from 0, each of 9, 7 and 17 hears **−95/729, 28/729 or 151/729** on the three remembered preparations. This report lands at credit 10 with ordinary priority or 12 with reversed priority. At ordinary priority, the complete ordinary books of 0, 9, 7 and 17 are identical across preparations through at least their respective credits **376, 372, 367 and 391**. Reversing priority changes the four common-prefix bounds to 376, 371, 367 and 391. Any single amplitude estimate from these four prefixes has worst-case absolute error at least half the spread, **41/243**. This bound needs no probability assignment. Later, 7 and 17 can identify the initial preparation and hence reconstruct the number *conditional on choosing the remembered response*. With the overwrite control those same three fourth reports are −59/729, 1/729 and 61/729.

**Implication for the microscopic rows.** The reference receivers deliver a persistent three-valued distinction and can time the late marks on their own clocks. The scalar wave is an additional instrument and rule. A prediction of the phase of a freely released excitation requires a native phase-sensitive reading and an independent clock and energy calibration on that excitation for OW-03. The three door labels supply no spinor sign, quantum measurement probabilities or constituent colour measurement. The [proper-time theorem](../../../../../Lean/Time/ProperTimeCalibration.lean) uses an affine calibrated history. The [reference-law phase argument](../PHASE.md) also requires scalar phase and calibrated momentum on the same mode.

Run `python3 -IBS check.py` for the independent standard-library check. It matches all working-contact words at both ends, reconstructs both signed recurrences from the first paid doors, verifies the common prefixes and tests the query forecasts. Run `python3 -IB acquire.py` in the model environment to reproduce the nine ordinary releases and their next payments. This requires only level-indexed repair. Add `--include-signed` to reproduce the auxiliary reports from the additional memory experiment. [Compact replay](replay.json)
