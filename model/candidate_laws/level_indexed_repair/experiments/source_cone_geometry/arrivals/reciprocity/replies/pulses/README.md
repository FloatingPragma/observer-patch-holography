# Can an observer predict a missed payment from two other payers?

**Yes. On 112 prepared Level 3 openings, 527's clock predicts which of 144 payments each of two other observers will miss.** It uses the order in which 520 and 524 pay it. The clock gives the same intervals when traffic from a third payer changes. Two outside counters check the readings, using different contacts. An extra unit at 273 shifts a relative phase measurable without seeing the launch. An extra unit at 537 leaves that phase unchanged.

These are ordinary settlements of level-indexed repair v0.1. We chose the opening stock, the contacts to read and the clocks. The reference payments drive the devices. The final law, physical proper time and identification of a particle remain open.

[Which grant moved the pulse?](source/README.md) · [Does the clock run faster?](source/RATES.md) · [Can two clocks tell a late reply from a rate change?](echoes/README.md)

## 2a · A payment the clock predicts

In the [last comparison](EXIT_PLAN.md) we kept two records out of the prediction. Observer 516 counts payments it makes to 541. Between each such payment and the next it asks whether 541 paid it back. Observer 530 does the same. In 144 successive intervals each should miss once. Use the same reference on the two books by matching their payments to one intake at 541.

Take placement one, seed 8803, ordinary priority, full supplies and no extra unit. Observer 527 sees the two payers in a pattern that gives relative phase 5. The reference is payment 151 to 541 on each book. We predict the gaps at offsets 44 and 99.

| Reader | First issue bounding the gap | Local credit at issue | Other payers heard before the next issue to 541 |
|---|---:|---:|---|
| 516 | 195 to 541 | 526 | 387 and 519 |
| 530 | 250 to 541 | 652 | 397 and 535 |

The [reader](omissions.py) gives the predictor neither detector book nor the outgoing tickets of 541. It opens the two books to score the prediction. Across 112 openings every predicted omission occurred, with no others in **32,256 positions**. Always predicting a payment misses 224 times. Moving each gap by one misses 448 times. These counts describe the given records. Many intervals share a preparation.

This was a follow-up on existing settlements. We had checked the payload copies and the other clock readings before registering the two gaps. The predicted positions come from the law's small transition table below. The calibration at 527 never uses the two gap positions in the records.

## 1 · What is running?

The [first preparation](PLAN.md) uses the left pair 273–520 and the right path 275–524–537. Both 273 and 275 have one collector contact. The [longer preparation](PHASE_PLAN.md) extends the second path through 542 to 541. The remaining contacts of the devices receive one payment each per turn from their working neighbours. We buy that interval at opening. There are no later grants or gates. With \(f\) other guaranteed suppliers as neighbours, \(1+3r-(r-1)f\) units suffice for a supplier to pay all three sides on each of its first \(r\) opportunities. Even if it receives nothing before its first issue, every later interval brings at least \(f\) units by induction.

Both preparations spend 10,200 units over all 2,550 working registers. The first guarantees 360 turns, the second 312. The traffic control withdraws the guarantee at 522 while preserving the supplies to the devices. The unspent balance goes to 0. A separate control withdraws the extra stock at 368. All data come from full settlements, including after the interval of interest. We use the service rule to predict the reports. Observers measure intervals by matching actual payments.

### Why these periods?

The [general period proof](TERMINAL.md) follows the missing payments in reverse door order. It also shows how two detectors recover a count between zero and 167 and why a large reserve can hide the rhythm for many periods.

Consider a path from the collector outwards. Assign its sites successive weights
\(1,3,8,21,55\), starting with \(w_0=0,w_1=1\) and continuing by
\(w_{i+1}=3w_i-w_{i-1}\). Work modulo the next weight beyond the path. Set weights outside the path to zero. At each site three times the local weight equals the sum over its three neighbours modulo that number. This gives periods 8, 21 and 144 for two, three and five sites.

For each available unit above the resident one, count the weight of its site. Add a correction for each site's ready door. Start the correction at zero on door zero. Advancing past a door from \(i\) to \(j\) adds \(w_i-w_j\). The three advances sum to zero modulo the period. Thus moving a unit within the path or paying it out leaves the corrected sum \(Q\) unchanged. This uses the [local conservation calculation](../../../../../particle_identification/charge/CLASSIFICATION.md) on an open device, with its input explicitly counted. Each incoming unit adds the receiving weight. All working inputs together add \(-1\) per turn since the only unpaid external contact faces the collector at weight one. Hence \(-Q\) advances by one. Adding a unit at preparation retards it by the weight of the site.

This arithmetic alone gives a period for the residue. A detector could miss some or all of it. The [finite check](period.py) runs the local transition table under those inputs, recording payments on every external door. With all initial hands it reaches one cycle on each path. The table covers the following initial extras above one resident.

| Path | Extras checked | Latest entry into the cycle | Payments to 527 in a period |
|---|---|---:|---:|
| 273–520 | 0 to 7 at 273 and 0 to 3 at 520 | 9 | 7 of 8 |
| 275–524–537 | 0 to 3 independently at each | 32 | 18 of 21 |
| 275–524–537–542–541 | None or one at any one site | 7 | 123 of 144 |

For each case the check matches the whole local configuration at entry and verifies return after exactly the period with distinct residues. The full settlements below test the predictions of this calculation. No observer has to read a stock, hand or residue.

## 2a · Reading two clocks from a string of names

At 527 keep L for 520 and R for 524. Discard all other payers, marks, outgoing payments, dates and boundaries between intakes. Given the priority, list the possible words by going round both cycles. Where both pay, use 527's receiving order. Where neither pays, write nothing. Save the associated positions in the cycle. This gives a table from a word to the next letters and the gaps between their dates. Two arrivals can belong to the same intake. A missed intake is also possible.

With periods 8 and 21 any two choices of starting phases are related by a shift because the periods are coprime. The 168 turns give one circular record of 291 letters. A listener starting late can read the clock, but cannot distinguish a change of initial stock from a later start.

With periods 8 and 144 there are eight possible relative phases \(d\), the left phase minus the right modulo eight. This difference survives any common shift. Conversely equal differences permit a shift by matching the right phases, which then matches the left as well. Each circular record has 249 letters. The table distinguishes all \(8\times249\) positions. At each priority some 237-letter windows coincide even at different relative phases. **238 letters suffice** to read the relative phase and position everywhere on these cycles.

| Test | Skip | Calibration letters | Predicted per opening | Openings | Correct later letters |
|---|---:|---:|---:|---:|---:|
| First devices | 80 | 46 | 400 | 48 | 19,200 |
| Same devices on fresh seeds | 80 | 46 | 400 | 24 | 9,600 |
| Longer device on fresh seeds | 20 | 238 | 249 | 112 | 27,888 |

At most two letters arrive per turn, so the skipped prefix covers the transient. The first tests used seeds 1477 and 31091. The fresh seeds were 8803 and 64129. Each uses placement one and both priorities. On all four controls without the extra supply at 368 the 46-letter window could not set the clock. Those four failures are separate from the table.

## 2b · Are the predicted intervals visible on other books?

Match each payment by sender, receiver and ordinal on that directed contact. For each letter at 527 find the next issue to 520 and the next to 524. They belong to the same full triple. For two letters in one intake the two tickets are the same for both letters.

* At 520 match the payment from 527 with the payment from 609 in the same intake. At 609 count the receipts from 560 up to that issue.
* At 524 match the payment from 527 with the payment from 537 in the same intake. At 537 find the preceding intake. On the first devices it contains a payment from 542. Count what 542 heard from 541 up to that issue. On the longer path use the payment from 514 and its count from 261 instead.

Use only differences at each counter. The records establish an event correspondence by local grouping and shared tickets. Co-membership in an intake asserts no physical simultaneity.

On the first devices 609 confirms **19,152 of 19,152** adjacent gaps. The original comparison at 542 confirms 17,640 and lacks an endpoint for 1,512. There are 984 unmatched letters. On the 24 pairs of runs changing the traffic at 522, the credit gaps at 527 change in 504 of 9,576 positions. The total credit span changes on every pair. The two-payer forecast stays the same.

### A second route tested on the new openings

When 537 does not pay 524, look for the payment from 524 to 537 just after the intake in question. Read the counter in that payment's receiving intake at 537. Where both comparisons exist, the second count is one greater. Use the first overlap to set this difference and test every other overlap. The [fresh trials](phase.py) check all the resulting intervals.

| New openings | Letters | Missing by the first route | Recovered by the second | Gaps confirmed by both counters |
|---|---:|---:|---:|---:|
| Short path | 9,600 | 494 | 494 | 9,576 |
| Long path | 27,888 | 1,680 | 1,680 | 27,776 |

On the longer path 336 of 13,888 credit gaps change with the third payer. For instance, on the full opening above, 527's first and last predicted letters are at credits 410 and 802. With the traffic change they are at 400 and 786. The outside readings remain 152 to 295 at 609 and 151 to 294 at 514. Both spans are 143. This comparison checks the counter units. All the instruments use a common service rule and guaranteed payments.

### Do the other readers see the same phase?

Leave out 527's book. Match its full triples using equal outgoing ordinals reported by 520 and 524. Use the first such pair from ordinal 40 with both direct comparisons. At 609 read the presence of 520 alongside the reference from 560, starting in the intake before the matched issue. At 514 read the presence of 537 alongside the reference from 261, starting in the intake after the matched issue. Each pattern determines its own cycle position, using eight and 144 consecutive readings respectively.

The outside comparison agrees with 527 on all 112 openings. The last 238 letters recover the same phase again. Against the corresponding zero-extra opening we find the following changes modulo eight, in agreement with the weights.

| Site receiving one unit | 273 | 520 | 275 | 524 | 537 | 542 | 541 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Change in \(d\) | −1 | −3 | 1 | 3 | 0 | 5 | 7 |

Giving 273 zero through seven units produces every phase. This also shows the ambiguity. For example, 273 and 541 each shift the reading by seven modulo eight. One unit at 537 and none leave the same relative phase. On the stated menu, \(n\) units at 273 give the same reading as any single change congruent to \(-n\). Without knowing the original preparation even the change is undetermined. The absolute phase of a particular event on an orbit can still predict the two other readers' gaps.

### Matching the prediction at the far end

Take the last eligible letter among the last 30 of the calibration. Follow 527's payment to 524 to the matching issue from 537. The intake before that issue must include 542. Its corresponding issue at 542 must pay both 537 and 541. The two other payers in that intake at 541, identified using only its incoming streams, are 516 and 530. Use those tickets as the reference at the two readers. The last letter works in 108 cases, its predecessor in four.

The table at 527 dates that letter on the 144-cycle. For each phase the rule predicts whether 541 pays each of its two external doors. The omissions are at phases 40 and 95. Subtract the reference phase modulo 144 to predict the positions on both books. Each reader checks its own next 144 intervals between payments to 541.

## 2a · Does the clock occur without these supplies?

**We found no complete continuation on the ordinary openings.** In the [transfer test](ORDINARY_PLAN.md), we exchanged the roles of the two branches. Station 524 now fed L, 520 fed R and the latter paid the corresponding doors in the other cyclic order. This changes the shortest sufficient words from 46 to 54 and from 238 to 246. With the new supply purchases the clock predicted all 400 later letters on four short preparations and all 249 on 32 longer ones. The intakes also agreed on which consecutive letters arrived together.

We then gave each working register four units. On each opening, 30 receivers sit midway along a simple path of four contacts between two distinct registers next to collectors. Try both assignments of L and R, both clock designs and both orientations, using each receiver's own priority. The complete streams contain 695 to 840 selected receipts. Try every position with enough room for both calibration and test. The windows overlap.

| Calibration length | Windows tested | Matching openings of the word | Longest correct continuation | Required |
|---|---:|---:|---:|---:|
| 46 | 75,948 | 4,122 | 21 | 400 |
| 54 | 74,028 | 117 | 13 | 400 |
| 238 | 66,108 | 0 | — | 249 |
| 246 | 64,188 | 0 | — | 249 |

Seeds 9239 and 79333, each at both priorities, give four complete Level 3 settlements at placement one. The acquisition enumerates eligible readers by walking from the collector neighbours. The [reader](scan.py) reconstructs them by looking out from the centres. A matching prefix alone would admit 4,239 failed forecasts. This tests those words on those openings. Other locations, scales, power histories and clocks remain possible.

## Scope and replay

These comparisons show how to read a repeatable local clock, an enduring relative phase and a response elsewhere from the same contacts. All the checks use supplied power over finite windows. Two commensurate frequencies can still repeat, so an isolated word cannot count whole elapsed periods before its first letter. The response can be a driven property of the apparatus. It establishes no free particle, electric charge, rest energy or independent metric.

Run from this directory. The readers verify the archive hashes. The acquisitions need NumPy and a C compiler and compare the archived records with new complete settlements under both traversal orders.

```text
python -IBS read.py
python -IBS phase.py
python -IBS omissions.py
python -IB settle.py
python -IB extend.py
python -IBS scan.py
python -IB ordinary.py
```
