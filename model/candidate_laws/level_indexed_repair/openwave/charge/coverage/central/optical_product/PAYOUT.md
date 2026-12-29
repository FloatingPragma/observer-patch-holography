# Can P tell what D kept? · OW-01, OW-12

**Yes, on the signed instrument.** When D pays X, its original −1 becomes +2 at D and −3 at X. When D pays B or N, −1 stays behind. P can identify the +2 case by hearing a hit on one copy and a gap on another. Both values at D would look the same [modulo three](README.md). Both also predict the same full-turn phase if a step is a third of an electron unit.

This is a new paid test of [the optical team's measured handoffs](../../../../../experiments/particle_identification/photon/charged_target/converted_pair/EXTENDED.md). It uses level-indexed repair v0.1. The final law remains open. The price scale is a declared calibration. The interpretation as electric charge remains a separate question. [Plan, failed prediction and correction](PAYOUT_PLAN.md) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=optical-payout)

[Follow-up with a turned relay](RELAY.md). On 72 cuts the same fixed relay gives 44 correct answers. P recovers all 72 with a reference on each copy.

## 2a · Two questions for one receiver

Prepare the Level 202 flight from 1940 with D's first door set to B, N or X. The incoming payments through B→D are identical across those three preparations. Pause on D's first receipt or after D's first unrestricted payment. All readings below use fresh copies at these cuts.

On each copy allow D two attempts to pay. Give D **two grants on the first copy, one on the second**. Park any unused grant at held T. N and Z each get two grants and two payment opportunities, in that order after D. K gets four grants and three opportunities to provide one closing receipt. The ten grants and the closure protocol are common. P counts a hit (1) if Z pays it before K closes the question, otherwise a gap (0).

* N begins vacant before the original payment. N reaches Z on its second issue, affordable exactly when D has paid N.
* Z likewise needs N's receipt to reach P on its second issue.
* After paying X, D holds one and faces B, then N. It can reach N with two new grants. With one, it can afford only B. P therefore hears **10**.

The old seven-worker probe clears the pending issue itself. Its opening after priming is identical before and after payout at a fixed first door. Restricting the number of opportunities preserves that difference.

## 2b · Distinguish the six cuts

The columns in each word are separate matched inquiries. Each position gives (D opportunities, D grants) in this order, (0,2), (1,2), (2,2), (2,1), (1,0). Only the middle pair of questions 3 and 4 is needed to identify +2. If payout is independently known, question 2 alone suffices.

| First door at D | Before D pays | After D pays | Retained on the signed scale after payment |
|---|---|---|---:|
| B | 00110 | 01110 | −1 |
| N | 01111 | 11111 | −1 |
| X | 00000 | 00100 | +2 |

The source mark meeting a local bit at D writes D's page at its first receipt. It remains dated (D,1) throughout the marked trials. Removing the marks leaves every answer unchanged. Both optical senses, collars three and four and the local B launch agree. The B replacement even gives the same local prices and inquiry traces. The upstream funder is unresolved by these comparisons. P reads its own incoming words and needs no access to D's page. The protocol uses controlled copies and funded challenges. It gives no claim of a nondestructive measurement on a single flight.

### Why five fixed questions suffice and are needed in this family

Keep the two relays fixed. Allow any nonnegative number of opportunities and grants at D before the relays act. To reach N, the thresholds (minimum opportunities, minimum grants) are, in order,

| Cut | Threshold |
|---|---|
| After N | (0,0) |
| Before N | (1,0) |
| After B | (1,1) |
| Before B | (2,1) |
| After X | (2,2) |
| Before X | (3,2) |

D starts with two units before its first payment and one afterwards. Its outgoing doors cycle B,N,X. N already has a receipt after the N payment. These facts give the table. Each question splits the ordered list at most once because both thresholds are nondecreasing. Five adjacent gaps need five fixed binary questions. The observations above attain this bound. Choosing questions adaptively on copies reduces the worst case to three. Start with question 2, then use question 1 on a hit or question 3 on a gap. Resolve a remaining tie with question 5 or 4 respectively. The adaptive result follows from the table.

### What failed

The first relay used three grants at N and one at Z. It let Z reach only C. [All 192 controls](unresolved.json.gz) returned a closing word alone. After redistributing one grant, [four questions](payout.json.gz) identified the positive remnant. Our prediction that they would separate every case failed. D can reach N immediately after paying B. This gave 0111, the same answer as before paying N. The [fifth question](five.json.gz) removes the additional grant at D and distinguishes them.

Run `python3 -IBS payout_read.py` for the [independent reconstruction](payout_read.py) and `python3 -IBS lift.py` for the [conditional scale bound](LIFT.md). Run `python3 -IB payout.py` with the native dependencies for the [240 inquiries and 192 controls](payout.py) on each collar. The four original inquiries are also verified as an exact subset of the five.
