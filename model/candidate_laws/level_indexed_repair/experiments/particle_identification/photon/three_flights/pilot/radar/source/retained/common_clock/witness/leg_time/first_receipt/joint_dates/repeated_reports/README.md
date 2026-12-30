# How long does a paid exchange take on the first sender’s clock?

**On two bounded Level 202 guides, 417 sent eight reports to 160 and received each answer before its next receipt from 422.** Waiting at 160 for two further receipts from 1601 moved the first three answers from 417’s local intervals 3, 4, 5 to intervals 4, 6, 8. The other receiver, 320, independently confirmed a held prediction about its own clock. [Signed receipts](early_rounds.json.gz) · [Cold reader](read.py)

### The flight and the wait · 2a and 2b

Keep the two original twelfth-mark reports and the marked 1950 science launch on the negative guides 4/1/1603 and 4/2/189. At its third receipt from 422, 417 buys one complete turn. It sends to 160 and to 320 on two actual doors. A reply at 160 is triggered by receiving that specific payment. Each succeeding turn at 417 is triggered by receiving the preceding answer. Each turn costs three grants and pays all three neighbours. The reporting apparatus collects the deposits after delivery. The buyers can match their cross-payments and compare their ordered books. [Original twelfth-mark control](../EARLY_REPORTS.md)

| Reading | 4/1/1603 | 4/2/189 |
|---|---:|---:|
| 320’s receipts from 327 before its first copy of the call made at 417’s third mark | 3 | 4 |
| 417’s receipt intervals containing the first three immediate answers | 3, 4, 5 | 3, 4, 5 |
| Same three exchanges, 160 waits for two further receipts before paying | 4, 6, 8 | 4, 6, 8 |

Interval 3 is the open interval between 417’s third and fourth receipts from 422. For the immediate eight-trip series the issue and return of trip j lie inside the same interval for each of the eight successive intervals 3 through 10. Thus the outward flight, the remote wait, and the return flight together take **less than that individual local interval** on every trip. On the delayed trial two distinct receipts from 1601 lie strictly between 160’s intake and reply. One complete interval of 160’s own clock is therefore spent at 160 on each delayed trip. Both three-trip arms spend six turns. This physical comparison needs no common clock rate.

With or without the science launch or its marks, deleting just the added paired tickets recovers every original signed ticket and label, including the original twelfth-mark reports, on all 32 early trials at both collars. After a later launch at 417's **twentieth** receipt, 320’s first copy comes after **20 or 21** of its own receipts respectively, as predicted from the original twelfth-mark trials. This late run restores all payment directions. In the marked live exposures it changes old labels at ten and eight homes, respectively. Starting at the third receipt gives the clean intervention above. [Prediction made before the held release](PLAN.md) · [Late controls](rounds.json.gz)

### What the books imply for one crossing · 2a

Suppose that all enrolled guide pilots are uniform with a common unit, and that all report and science transfers in either direction across **417–160** take the same time `τ`. Each receiver can have its own phase on each guide. Require that phase to stay fixed across all funding and launch variants of that guide. Under those hypotheses the sharp interval is **0 < τ < 1/2 pilot period**. The actual same-interval returns force the upper bound. The interval stays open even after admitting every pilot reading and the new receiver’s held prediction. In particular both 0.001 and 0.499 period fit.

The [finite dating check](durations.py) pairs every issue with its receipt and retains the order of each entire book. The 32 clean exposures give 16 distinct ordered histories. There are 3,238 constraints between pilot marks and the ends of priced transfers. For a proposed `τ` each frontier inequality is affine in the unknown origins and `τ`. The reader constructs weakly ordered assignments at 0 and 1/2 and a strictly ordered assignment at 1/4. Convex interpolation gives a strict assignment at every interior value. The remaining unpinned events can be strictly ordered between their dated anchors. At both endpoints strict order fails. Oppositely directed flight times and individual relay delays are more weakly constrained when reciprocity or uniform periods are relaxed.

This is a time comparison on the two named guides. The gravity survey’s five stations 0, 1, 2, 4 and 6 use other contacts. Their radar comparisons would need their own paid signals and returns on the same source preparations. The 417–160 bound supplies no range for those stations.

Run `python3 -IBS read.py` and `python3 -IBS durations.py`. With the simulator’s NumPy installation, run `python -IB acquire.py --width 3` and repeat at width 4. Add `--start 20` for each late control.
