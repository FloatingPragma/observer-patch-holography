# Two neighbours count exits and infer funding at a covered outlet

**The observers can recover both counts when they can repeat the preparation and probe its endpoints.** With all six outlet notebooks sealed, twelve neighbours recover all 1,344 local exit counts and direct funding amounts on the two Level 0 banks. The same instrument works at a physical outlet on the prepared complete Level 202 sphere. These measurements establish how many units entered and left. Several assignments of the original grants to individual exits can agree on both counts.

[Plan](PLAN.md) · [Native probe reports](probes.json.gz) · [All 1,344 predictions](predictions.json.gz) · [Scores and Level 202](readings.json)

## What changes for observer 21

In the [passive test](../../../outlet_bounds/README.md), station 21 counts **three** collector payments between two issues at 32. No intervention or source information enters that count. To locate them in the original exposure windows, observers 21 and 25 now also compare reports from separately probed copies of the cleared openings and endings.

| Level 0 bank | Exposure numbers, starting at zero | Exits at 32 in those exposures | Direct grants at 32 |
| --- | --- | --- | --- |
| 0 | 1, 3, 4 | 1, 1, 1 | 0, 1, 1 |
| 1 | 3, 4, 7 | 1, 1, 1 | 1, 1, 1 |

For example, in bank 0 exposure 1 the two neighbours together sent one unit to 32 and received none back. The next door led to collection before the exposure and to 21 afterwards. Thus one unit exited and the outlet received no direct grant. The three marked exits belong to separate funded exposures in each bank. [Which donors could have paid each exit?](../OUTLETS.md)

## An active measurement with a positive end on each clock

Each covered register has two distinct working neighbours and one collecting door. Use a copy of a cleared preparation with one resident at each working register. Admit one grant at the covered register. Give three grants each to the other working payers of both witnesses, all on the same lane as the covered register. These marker payers use all their doors once. Each witness therefore receives a marker and then issues a payment. Its own first issue ends the reading. Only receipts before that issue enter the test. A later return cannot get there first under the alternating lane rule.

If neither witness heard the covered register before paying, its first door collected. Otherwise the named recipient identifies the door. Either answer has positive local records. The proof uses no timeout or synchronization of the two observers' clocks. The grants on the copies change those copies. They never enter the original window's balance.

To learn the order once, repeat the measurement on another copy with two grants at the covered register. A missing recipient among the two payments identifies one collection. The difference between the one-door and two-door sets gives the second door. The third follows by elimination. The reader also checks the complete sequence against a repeated calibration at every cut. After the initial calibration, retaining just the one-grant response at every cut produces the same answers.

There is a reason to calibrate. Call the recipients A and B and the collector C. From A to a next door B, one payment in order A,B,C and two in order A,C,B can both give one receipt at A and none at B. The exit counts are zero and one respectively. The second probe distinguishes the orders.

## The counting implication

Let $P$ be the working door just before the collector in cyclic payment order. Let $X$ equal one when the next door collects, zero otherwise. Paying $P$ raises $X$ by one. A collector payment lowers it by one. The third payment leaves it unchanged. In the original unprobed window write $R_P$ for the receipts at $P$ from the covered register, $O$ for the receipts at both working neighbours from it, and $I$ for their payments to it. Hence

$$E=R_P+X_{\rm start}-X_{\rm end},\qquad G=O+E-I.$$

Here $E$ counts hidden exits. The second identity counts direct grants $G$ when the covered register opens and closes with equal stock. The first holds for any number of ordinary issues, independent of stock. The [Lean proof](Endpoint.lean) covers the cyclic identity and its combination with the balance premise. The apparatus and the correspondence to those variables are checked separately. [Native law](../../../../service.c) · [Reader](read.py)

## The original two-versus-three control

For the [two indistinguishable visible histories](../../../../openwave/collection/unknown-grant.json), the 37 visible books agree through clearance. Give one grant to 35 on a continuation of each ending, with the markers above. Observer 28 has credit 78 in both original runs. In one continuation it receives payments from 15 and 31, then pays on credit 80. In the other it also hears 35, then pays on credit 81. Observer 22 receives its two markers and pays. The two possible endings are now distinguished.

Both start with the collecting door ready at 35. The unprobed working flow at 35 is zero in both arms. One ending leaves the collector ready, the other leaves the door to 28 ready. The formula gives zero or one additional grant and exit at 35. Together with the two visible exits the counts are **two and three**. The passive ambiguity remains exact up to the added interrogation.

## One witness on a continuing history

For **exit counts alone** there is a smaller instrument. Use only the witness P whose door precedes collection. Give the covered register two probe grants. Of the three possible first pairs of doors, only *collector, other neighbour* misses P. Let \(B\) be the number of receipts from the covered register at P before P's first new payment. It is zero or one, and \(B=1-X_{\rm end}\). This gives the flag with one observer. Using this observer's own reports at both cuts recovers all 1,344 fixed-window counts after calibration.

To dispense with the opening copy, begin **just after the covered issue identified by one receipt at P**. The collector was next at that point. Choose a later clearance, then append the challenge. The number of exits in the original interval is the number of further marker receipts through clearance **plus B**. The extra receipt in the probe supplies information about the earlier interval. It is excluded from the physical exit count. [Proof of both identities](Endpoint.lean) · [Single-witness reader and continuation](one.py) · [Clock readings](one.json)

* At 35 the calibrated witness is 22. Its last prior receipt from 35 is at credit 77, entry 156. Both original histories leave it at credit 78. On each actual continuation, fund 35 twice and its neighbour 13 three times as a marker source for 22. Observer 22 hears 13 and pays on credit **79**, or hears 13 and 35 and pays on **80**. Those readings imply zero and one exit respectively since the last marker. No opening copy or report from 28 enters this comparison. Across the two Level 0 banks the last-marker test finds zero exits on 131 endings and one on 1,213.
* On the Level 202 batch, 1801 receives the first marker at credit 1, the ninth at credit 14 and ends at credit 16. Its next three payers are 1888, 1806 and 272. It pays on credit 19. Eight further markers and the challenge give nine exits after the first marker. The same report gives one after the ninth. Counting from the original opening requires the opening flag too and gives ten.

This uses a calibrated orientation, a known clearance at which to add the paid challenge and a positive local end to its reading. It changes the start of the interval when the opening copy is omitted. Funding additionally needs both working flows.

## Acquisition and transfer

* **Whole Level 0.** The simulator starts from both registered seeds. It replays the published grants, reconstructing the intermediate commissioning grants from the balances at uncovered stations 0–31. All original local words and cut lengths agree with the archives. At each of 114 cuts per bank, copy the actual settled bank before probing. The three outlets on one lane have disjoint witnesses and can be probed together. The decoder only sees the working neighbours' counts and their incoming probe sequences through the first issue. It opens the scoring books and grant masks afterwards. On 224 science windows, 1,100 of the 1,344 comparisons have zero net working flow. All 624 hidden exits and all 624 direct grants are recovered at their own outlets. Using only $R_P$ makes 172 errors.
* **Prepared complete Level 202.** At physical register 272 (triangle 136, lane 0), neighbours 369 and 1801 read the outlet. In the batch, 1801 receives nine marker payments on the predecessor door. The collecting flag changes from one to zero. The pair receives 19 working payments and sends 13. Thus the full exposure has **ten exits at this outlet and sixteen direct grants**. The [earlier three](../full/README.md) fall between particular markers inside that exposure. All 19 windows agree, including the sixteen separate releases, the single release and the sham. The original words and added probes reproduce on physical collars of four and six contacts. No paid probe contact used an artificial edge.
* **Domain.** The copies, clearance boundaries, grants, matching of apparatus and contact identification are supplied. This requires repeatable preparation and access to fund the covered site. The added reports are simulated follow-ups. They do not retroactively make the hidden funding readable on a passive one-off exposure. The two witnesses compare their own records. No claim is made that a third station received their combined answer.

Run `python3 -I -B acquire.py` here to repeat the acquisitions and `python3 -I -B read.py` to score the reports. The [acquisition](acquire.py) records the source file digests. The reader checks those before reporting its results.
