# Recovering the incident contribution after the flight has gone

[Two local clocks](return_phase/README.md) recover the same incident reading under a different drive. A calibration restricted to 54 recurring settings gets one of the physical withdrawals wrong. Paid tests on all 81 starting settings resolve the ambiguity.

**On the 1940 preparation, three different exits give the same reading for what entered W.** The later buyers recover the pair **(1, 1)** after subtracting a matched trial in which W parks the surplus. Their two counters use arithmetic modulo 18 and modulo 3. A second instrument reads the same pair using only subsequent entries at N. Both work on the two measured Level 202 collars.

## 2a and 2b · Follow the same arrival, then change its route

W = 32670721 receives the sixth payment of the flight, from 32670726. W next pays N = 33358336. Turn N before launch to choose its next payee W, P = 33363969 or Z = 33358343. Allow only these four workers to pay. Each has one resident and W has the only surplus. Keep all six exterior buyers passive. Clear to the first buyer with **no** alignment, deposit replacement or grant in between. On a separate copy take the surplus into custody at W instead. Now begin the inquiry, withholding all earlier entries from each decoder. The three preparations agree on the entering W ticket. Their N records include different prior turns.

| N sends to | Buyer paid | Later pair, flight intact | Later pair, withdrawn at W | Difference |
|---|---:|---:|---:|---:|
| W | 32670726 | (3, 0) | (2, 2) | **(1, 1)** |
| P | 33360896 | (5, 2) | (4, 1) | **(1, 1)** |
| Z | 33358338 | (7, 0) | (6, 2) | **(1, 1)** |

The middle route allows a closer check. Restart observation at the next two captures on **the same flight**. Keeping the original unit in play gives (5, 2) throughout. The three continuations rejoin exactly, including the later ticket ordinals. The alternate routes in the table test the prediction when those histories differ.

| Withdraw at | Payment on original route | Remaining reading | Contribution removed |
|---|---:|---:|---:|
| W | 6 | (4, 1) | (1, 1) |
| N | 7 | (2, 2) | (3, 0) |
| P | 8 | (4, 0) | (1, 2) |

The change in the withdrawn contribution is exactly compensated by the change in the guide. The alternate eighth payment to Z removes (7, 0), leaving (0, 0). In a separate test, reorient all workers to a common setting before redeeming each capture. A fresh local grant then reproduces every inquiry word of all ten readers. These instruments can identify the pocket, while the origin of the original surplus remains ambiguous from the replacement test. [Unaltered flight](intact.json.gz) · [Two changed routes](fork.json.gz) · [Calibration and replacements](books.json.gz)

## 1 · What is conserved

Use the [stock-and-door classification](../../../../charge/CLASSIFICATION.md) on the four workers. Count each external buyer as zero for this measurement. Three payments at N advance one full turn and pay W, P and Z. Each leaf's turn pays N and two exterior buyers. These four relations give exactly [54 additive classes](SECTORS.md). Their sum counts both the contributions on stock and those left in the changed ready doors. The numerical origin for each door is its commissioning position. Differences relative to matched withdrawals remove this choice.

## How to read the answer after clearance

* **Six buyers.** Admit one unit at N and wait for the exterior receipt. If it reaches that leaf's first buyer following its N door, repeat at N. If it reaches its second buyer, admit the second unit at the leaf instead. Always pay N last. The three receipts identify the full pair. Without feedback, four consecutive N admissions suffice. Keeping only the totals gives 15 patterns on reachable starts, of which 12 confuse different ternary values. The protocol supplies the admission order and relays the first answer to choose the second donor. [Proof of optimality within this protocol](SECTORS.md)
* **N alone.** Admit seven successive units at N, clearing the workers between admissions. Read N's ordered issues and receipts from the known inquiry origin, ignoring grant boundaries. By at most **nine local entries**, including at most three receipts, a prefix identifies the starting setting among all 81 calibrated settings. The first seven bytes on the intact P route are `01 02 00 01 02 00 05`. The decoder waits for an actual distinguishing entry. It never has to interpret silence as an end signal. On the 54 settings reachable from the aligned opening by ordinary admissions, six grants and at most eight entries suffice. One fewer grant in each case can leave a shorter whole word indistinguishable from a prefix of another word with a different ternary reading.
* **Batch control.** Give N six grants together and let the first affordable payer in order N,W,P,Z issue one job at a time. The final stocks and doors always match six serial tests. Only 18 different N words occur on this batch protocol. Some belong to different classes. Time ordering matters to this local measurement.

## Three readings of the same standards

Let A be the [signed nine-outlet score](../../../../energy/rest_pair/optical_x/mobile_meter/single_redemption/integrality/README.md) and B the [equal-job score](../../outlet_zeros/anchor_probe/README.md). For inputs at N,W,P,Z, their measured unit coefficients are respectively (0,0,−1,1) and (0,−1,0,1). For m units counted with these additive stock gains, the later pair is

$$
(\alpha,\beta)=(3m+2(A+B)\bmod 18,\quad A-B\bmod 3).
$$

Substitution on each of the four admissions proves the formula for all sums. A and B here use their own complete calibrated surveys. The later pair comes from new work on the four-worker apparatus. This comparison neither equates their physical boundaries nor assumes a common clock rate.

Every additive scalar modulo three on the pair assigning N zero and Z one is $\alpha+j\beta$ for $j=-1,0,1$. All three possibilities occur in the **four singleton calibrations**. The middle instrument assigns one minus buyer 33360896's [inverse-command contrast](../README.md) on a single input. Its additivity under joint loading is not assumed.

| Calibration modulo three | N | W | P | Z |
|---|---:|---:|---:|---:|
| Signed, $\alpha-\beta$ | 0 | 0 | 2 | 1 |
| Normalized inverse, $\alpha$ | 0 | 1 | 1 | 1 |
| Equal-job, $\alpha+\beta$ | 0 | 2 | 0 | 1 |

Two controls show why both readings matter. W+P+2Z and 2N+2Z give the six buyers identical intake words during loading in each of three command settings. The later test recovers (16, 0) and (2, 0) after the guide blank. Conversely, three W grants, three P grants, three Z grants and one N grant all give (3, 0). They have **four different** early intake patterns, then identical new words in all ten notebooks under all three follow-up protocols. Absolute earlier ordinals are excluded from that last comparison. [Independent price comparison](compare.py) · [Four equal readings](three.json.gz)

This resolves an ambiguity in the work calibrations. A physical identification of the electron still needs an independently calibrated electromagnetic coupling and an inertial measurement on the same excitation. These 54 classes depend on which workers pay and which buyers are held. They give no particle multiplicity.

[Two decays on N’s own 14-receipt clock](lattice/README.md) · [Why the ungrouped drive fails a joint reflection test](lattice/SINGLE.md)

## Replay

[Initial plan](PLAN.md) · [Complete ticket checks](read.py). The intact and changed routes, the two-price identity and the four equal readings are follow-ups. Run `python3 -IBS sector.py`, `python3 -IBS read.py` and `python3 -IBS compare.py`. For the native experiments run `python3 -IB` on each of [acquire.py](acquire.py), [intact.py](intact.py), [fork.py](fork.py) and [three.py](three.py).
