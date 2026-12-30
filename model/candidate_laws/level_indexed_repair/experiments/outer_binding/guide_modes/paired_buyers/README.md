# Buying work in pairs outside the guide

Two exterior receivers can distinguish a change of spatial parity with real purchases. The same 1,164 source grants leave them **70 spendable jobs** in three preparations. The flat preparation buys 35 pairs. Either odd perturbation buys 23 pairs and 24 further jobs at one end. Fixed, unshaped releases then test whether the same instrument predicts which occupied side station contributes to the paired sale.

### 2a · The buyers and the controls

Use the ordinary 31-station guide with occupied side stations attached at −6 and +6. Choose the first exterior neighbours at −5 and +5 as the buyers. On complete Level 3 these are observers 481 and 1333. On bounded Level 202 they are 197 and 895. Each holds its incoming deposits until the sale. The two buyers have no shared neighbour. They take turns trying to buy one ordinary outgoing transfer each. A pair completes when both purchases succeed. After the first refusal, all remaining stock that can pay a job is spent separately. Every counted job has a matching payee receipt. No new money enters during the sale. The clock for each station is its ordered notebook.

First prepare a positive background of 36 complete turns per line station. Perturb it by rounded versions of the previously surveyed even and odd work profiles, normalizing each to twelve extra turns at position +5. The odd change includes a deficit at the other end. All actual grants are nonnegative. The source funds the spatial shapes in this calibration. The chosen turns and conservation determine the grants, and the native science books record the resulting transfers. [Independent mode calibration](../work_ratio/README.md)

| Preparation on the two-returner guide | Fresh source grants | Paired rounds | Further jobs on one side |
| --- | ---: | ---: | ---: |
| Flat | 1,164 | 35 | 0 |
| Even increase / decrease | 1,394 / 934 | 47 / 23 | 0 |
| Odd increase / decrease | 1,164 / 1,164 | 23 / 23 | 24 / 24, on opposite sides |
| 384 launches from either attachment | 384 | 0 | 76 |
| 192 launches from each attachment | 384 | 37 | 1 on Level 3, 0 on Level 202 |
| Same 192 + 192, both side stations vacant | 384 | 32 | 0 |

A receiver with 24 or 48 incoming grants can spend 23 or 47. Directly giving the same amounts to the two vacant buyers produces the entire same sale transcript as the positive odd perturbation, including the confirming payees. Its science books are empty. With zero deposits neither buyer can pay. The buyers measure a real difference in balances. Those sale pages alone leave the origin of the balances undetermined.

A second control uses only paid guide work. Starting from the flat preparation, move six complete turns from −6 to +6, or the reverse. In both cases the 1,164 grants, equal 35/35 sales and every payee receipt agree with the flat sale. The guide’s independently calibrated odd reading nevertheless changes by exactly +12 or −12 weighted turns. Its even reading stays fixed. All guide workers return to their original balances and doors. This is a direct counterexample to identifying a separation energy for the odd mode from these two buyers’ sale pages.

### Which returner supplies the extra work?

In the held experiment, give 256 grants at one attachment and 128 at the other. Swap the two doses on each mounting. Keep both side stations occupied, one, or neither. Before these runs, the original guide survey and the independently recorded opening doors gave the following paired-sale predictions. [Frozen calculation](freeze.py)

| Occupied side station | Predicted pairs | Observed on both mountings and both dose assignments |
| --- | ---: | ---: |
| Only the more strongly funded side | 21 | 21 |
| Only the less strongly funded side | 24–25 | 24 or 25 |
| Both | 24–25 | 24 or 25 |
| Neither | 21 | 21 |

At Level 3 the prediction sharpens to exactly 25 when the west receives 256 and the eastern returner is occupied. Reversing the source strengths reverses which returner makes the extra paired work payable. In each campaign, 384 separate one-unit releases freely clear to a first vacancy under ordinary repair, retaining the worker doors between launches. A second physical preparation lets the first exterior receivers hold their deposits together for the sale. For all 6,144 free launches, the accumulated directed payment counts agree exactly with the held preparation, checked edge by edge. Pooling deposits is an explicit feature of the second apparatus. The free releases do not pay joint jobs by themselves.

For each buyer assign boundary value one to its own home and zero to the other empty homes. Choose the unique harmonic value at every working station. Multiplying each grant by the value of its source predicts a central count for that buyer. A complete three-door turn contributes zero error because the three payee values sum to three times the station value. The unfinished turn contributes one of three differences, determined by its starting door and its number of purchases modulo three. Adding their individual minima and maxima and rounding to integers brackets the number of deposits without using the closing hands or any science or sale books. Each empty buyer keeps its last deposit, so subtract one when a deposit exists. Taking the smaller spendable count gives the range for a pair. No independence or distribution of final hands enters. [Exact reader and matching purchases](read.py)

**OW-31.** A buyer can now redeem a parity-sensitive balance and predict the extra paired purchases contributed by one specified side station under an unshaped release. The two sale readings depend only on the two exterior balances. The direct replacement control reproduces them. An independently payable separation energy for each spectral level and a transition between those levels remain open. The row retains its Partial grade.

Run `python3 -IBS read.py` to verify the signed books and the exact bounds. Run `python3 -B acquire.py` and `python3 -B acquire.py --holdout` with the native dependencies to reproduce both acquisitions. When testing from a private directory, pass the path to the public `guide_modes` directory as the first argument.

[Replay the paired work purchases in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=paired-exterior-work)
