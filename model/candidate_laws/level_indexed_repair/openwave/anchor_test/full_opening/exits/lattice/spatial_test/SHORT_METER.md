# One local book predicts a rhythm and a purchase

**2a and 2b · OW-02, OW-03 and OW-30.** Give observer 11 a fixed test before the pilot starts. Record which neighbour pays or gets paid, in order. **Every trial has identical totals on every door.** The order predicts both what 11 will hear in a later rhythm experiment and what observers 13 and 16 will collect in a subsequent purchase. All three tests take place on the same copy.

[Instrument](short_meter.py) · [Three successive probes](measured_meter.json.gz) · [Phase and purchase](meter_transfer.json.gz) · [Check both](meter_transfer.py) · [Why the instrument preserves the purchase](PRICE_TURN.md#why-the-same-job-is-still-available)

## An example to try

Open complete Level 0 at 1744 with stock four, placement one. Clear the three listed grants one at a time. Carry out the fixed test below. In the first 83 postings observer 11 cannot distinguish these trials. On posting 84 it can.

| Preparation | Who pays 11 at 84 | Later payments from 14 | Later payments from 18 | Seven gaps at 11 | Later receipts at 13 and 16 |
|---|---|---|---|---|---|
| 9, 16, 18 | 14 | 1011010 | 1010110 | 3132231 | 3 and 1 |
| 9, 18, 27 | 0 | 1011010 | 1010110 | 3132231 | 3 and 3 |

The first question is the [phase test](PHASE_TURN.md). Give 300 at 1, 300 at 0 on reaching two new receipts there and two at 32 on reaching 54. A payment from 0 to 11 marks one pilot. Give one unit at 11 after the intake containing pilot 113. Record each payer's presence on pilots 127–133 and the issues by 11 between successive pilots through 134. A 1 in either payer column means that neighbour also paid in that intake.

Then clear, give two each at 33 through 37 together, clear and give the [eleven compensating grants](PRICE_TURN.md) together. Clear again. Buy one bid at 18, clear and send a probe from 26. Count only receipts during the probe. The [job](PRICE.md) requires three at each listener. **The same rhythm allows success and failure.** The local reading at 84 distinguishes this pair. The general forecast uses a longer prefix.

## The test before the pilot

Use the six fixed sequences in [BLOCKS](short_meter.py). The laboratory clears each grant individually. Each sequence interleaves two copies of the same twelve grants. At 11 just keep writing, without marks for the boundaries between grants. No foreign credit, pilot number, preparation label, simulator step or elapsed time enters the reading. The laboratory supplies the start, funding and clearance procedure.

The [return proof](PRICE_TURN.md#why-the-same-job-is-still-available) gives two consequences.

1. Each 24-grant sequence returns every next door. During all six, 11 pays 60 times through each outgoing door. It receives 60 payments from 0 and 48 each from 14 and 18. These 336 entries cost the laboratory 144 grants. The experiment tests what can be learned while preserving later routes. It has no net work gain.
2. A possible set of next doors predicts its own test record by following each grant until collection. Group possibilities giving the same observed prefix. Once every survivor agrees on the next doors, the path of any subsequent separately cleared single grant follows by induction. This predicts the next job and its successors. It also predicts the driven pilot experiment by the ordinary service. Its funding depends only on new counts, and the first payment starts at 1. An initial idle service leaves no mark.

Take [the extended menu](PRICE_TURN.md) of 10,707 starts. It gives 10,622 distinct sets of next doors. Each such distinction is observable in principle by asking the differing worker to issue once on a fresh copy. After successive test sequences the number of distinct books at 11 is **5,439, 9,328, 10,382, 10,577, 10,614 and 10,622**. Even the first 312 postings suffice. The pair (18,22,29) and (18,22,30) agrees through 311. The purchase forecast lets the test finish before the purchase begins.

## What matters in the reading?

- Keep only receipt versus issue and 9,944 different books remain. Keep just the incoming payers in order and there are 10,612. Keep the payers and where issues occur, hiding every outgoing door, and all 10,622 survive.
- Separating the two halves of each funding sequence can lose information permanently. For six explicit pairs, **every permutation of the twelve grants** gives identical signed contacts within the pair. Each permutation returns the next doors, so arbitrary repetition of those tests also fails. The checker exhausts all 59,875,200 orders by reusing a comparison only when the remaining grants, both next-door lists and both unmatched word endings agree. This takes 1,728 different remaining grant multisets for each pair. Interleaving the two sets of grants before completing a return breaks all six ties.
- The choices of order and cut were made after inspecting this finite menu. Nothing establishes that 312 postings work for another preparation family. Identical doors suffice for these subsequent routes. Earlier history and absolute clock reports can still differ.

## Native checks

We fixed the orders on the possible responses. We then compared with subsequent payments on newly run native copies. The reader builds its dictionary from the law and consults only 11's first 312 postings. The acquisition labels are checked separately.

| Experiment after the test | Native runs | What the forecast gets right |
|---|---:|---|
| Clear one grant each at 26, 16 and 13 in sequence | 10,707 ordinary and 111 reversed | Every signed contact of all three probes. The ordinary trials yield 504 distinct triples of count pairs at 13 and 16. The first probe alone meets the job on 463 starts. |
| Phase operation, compensation, bid at 18 and probe from 26 | 113 at each priority | Every signed posting at 11 from pilot launch through ordinary restoration, then the bid and probe books at all workers. The two payer streams and seven gaps give 37 distinct readings. Including the final pair of counts gives 54. |

The 111 checks use blank, the [ten original ties](PRICE_TURN.md), six pairs surviving all twelve-grant orders, the 311-posting tie and the 76 ordered triples. The phase experiment adds (0,25) and (2,29). It predicts one versus three triple payments in seven for those two. It also predicts the previously troublesome (2,10,6), where a fixed shift of the two streams [gave the wrong answer](PHASE_TURN.md).

A finite classical payment rule accounts for the results. This establishes a shared calibration of two laboratory readings on this menu. Equal totals give equal single-entry frequencies under uniform sampling. A quantum phase, undriven mass frequency, independently calibrated elapsed time and wavelength remain unestablished. In particular the purchase measures a specific job. Assigning its cost to the energy of the rhythm would require another argument.

Run `python3 -IBS meter_transfer.py` here for both archives and the exhaustive comparisons. With the repository Python environment, run `python -IB measured_meter.py --native` and `python -IB meter_transfer.py --native` to regenerate the signed records in memory and compare them byte for byte. The [first archive reader](measured_meter.py) gives the exact menu order and slot conversion.
