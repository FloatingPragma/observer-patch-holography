# A second timing path outside the signal circuit

**Three readers can compare six clock contacts without any timing assumption at a signal station.** On a revised six-stripe preparation at bounded Level 202, the primary and secondary receipts numbered **3 through 9** all have the same spacing if the exterior passages repeat at fixed local inputs and two turns of memory. The twelve-job price on a single launch completes three cycles over those six intervals. Neither the absolute duration nor the position of a secondary mark within the interval follows.

The [four-stripe experiment](README.md) needed cross-launch controls and a memory restriction at the signal reader to time its second clock. The reader can remember its entire previous history in the new comparison. Level-indexed repair v0.1 is unchanged. The final law remains open. [First plan](SIX_PLAN.md) · [Revised plan](TRANSFER_PLAN.md) · [Native releases](six_run.py) · [Independent comparison](transfer.py)

[Two local payments](LOAN.md) reproduce the later records of the signal with no excess on any of seven work meters. [Two outside replies](RIM.md) distinguish the alternating response and predict all seven bills on the whole Level 5 mounting.

## 1 · Designing the preparation

The second clock payer used to hear from the reader alone and immediately pay it back. To connect that echo to a comparison outside the circuit, require a second issue alongside each clock payment. Keep the eight-step route, the reader's initial primary issue and a periodic stripe table. On each lane a stripe supplies one starting door and a first dispatch of one or two payments. On the next visit it uses the remaining doors. Require that each neighbouring stripe supply the necessary intake count, and test which door advances the change on each of the eight steps.

The [enumeration](design.py) gives no such tables of width one through five and seven at width six. The recursion tries all six door and count choices on both lanes at each stripe. It discards a row when the route or a clock fails and a triple when the middle row receives the wrong number. It tests the two wraparound triples as well. This minimum holds only in this class.

**The first design missed its forecast.** Through fourteen planned intakes at Level 202, the left reader gave fourteen exact intake predictions, the middle twelve and the right ten on every setting. On the complete Level 5 sphere the corresponding lengths were ten, ten and eight out of ten. Both enumerations agreed. A companion bit alone can miss an extra clock payment. These lengths require the exact payer set and the price. All attempted purchases remain in the [first archive](six.json.gz).

On the repeating interior, one isolated negative change in the first design can advance 36 chart units horizontally in 48 transfers. For designs two, three and five, [both signs](../../routes.py) have zero eventual displacement on every isolated route. This calculation establishes no cause for the late misses in a finite release. We used the seven blanks as design data. Of the zero-drift designs, two and three keep the original first four stripes. Only the third connects all six clocks on the enrolled exterior panel. Hold its table fixed across the other 63 launch combinations. The [second archive](transfer.json.gz) includes all seven blanks.

## 2b · From one exterior return to six rates

The reference is the interval between consecutive receipts from 63104 at 63111. Its four passages follow

    63104 → 63111 → 63106 → 63111 → 63104 → 63111.

At Level 5 use the corresponding loop from 1978 through 1983 and 1980. On a four-stripe blank with the original 52 books unchanged, a path compares the third and fourth reference receipts to the third and fourth receipts from 64130 at 64135. Subtracting these two comparisons gives the [earlier R](README.md). The reference loop uses the same four signed responses on both six-stripe preparations. Carry the standard between preparations only when these four responses transfer at the same level. Each level keeps its own R.

**The rate test.** On each blank, pair tickets by contact and ordinal. Form a graph with one vertex per payment. Connect a receipt at an exterior station to the delivery of an issue following that intake. Keep only comparisons whose signed local terms repeat when every ordinal advances together. Require the previous two turns at the responding station to match too. Use no response at any of the 21 circuit sites. The clock payers do receive payments from those sites.

Start at receipt three of the reference. Use starting ordinals two through four on the paths. For each of the six deliveries find a path to its third receipt. Copy the path at successive ordinals. If the delay of a matched passage repeats, the signed sum along that path stays fixed. Subtract two successive comparisons. Each clock interval must then equal one reference return. This uses the same argument for all six paths. It requires no synchronized clock origins. The dates the checker constructs separately only demonstrate consistency.

**A result allowing arbitrary local memory.** At each fixed ordinal, compare the path on the blank with that same path on each launch. Every responding station has the identical earlier local journal through the matched turn, including the payloads. Its local preparation also stays fixed. Even if its delay depends on that entire record, a repeatable response gives the same offset from the matching reference receipt across launches. This also fixes the difference between the two clock dates at one reader across launches. It leaves variation between successive ordinals possible.

| Preparation | Level | Planned receipts on each clock | Common interval comparison |
|---|---:|---|---|
| First | 202 | 3–7 | 3–5 |
| First | 5 | 3–5 | 3–4 |
| Third | 202 | 3–7, extended test through 12 | 3–9 |
| Third | 5 | 3–5 | 3–5 |

The comparison requires the same translated path over the window. Extending by one receipt loses a path even on the blank. This is a limit of this certificate. Other comparisons could reach farther. The reader checks two assignments consistent with the orders and measured path terms on each six-stripe instrument. In units of R/48 the secondary mark follows the primary by 16 or 24. A fixed offset on a terminal payment changes no timing equation at its recipient because the proof uses none there. A calibrated fraction, physical proper time and a common phase origin remain open.

## 2a · Work and the longer forecast

Use the [same readers, payer pairs and prices](README.md#2a--why-the-two-controls-matter). Each setup tests 64 combinations under both enumeration orders. At Level 202 these also change the outer collar from 28 to 32. On the third design each of the **18** intakes through the ninth secondary receipt has the predicted payer set and price at all three readers. The clock payment closes the intake. At a single-launch site each clock therefore gives the alternating prices at receipts 3 through 9. On neither and both launches each clock gives a constant price. A recurring bill can be a property of the prepared detector and traffic. It gives no independent measurement of the rest energy of the disturbance.

The extended prediction through 24 intakes failed. For each collar the lengths of the correct initial sequences were as follows.

| Reader | Correct initial intakes and number of settings |
|---|---|
| 65266 | 19 on 32, 21 on 16, 24 on 16 |
| 65180 | 23 on 8, 24 on 56 |
| 64128 | 24 on all 64 |

On complete Level 5 the third design times the enrolled receipts, but the left reader 1576 misses the tenth intake on 32 settings. Readers 2034 and 2018 give all ten. At this level the companion can arrive after the clock payment. Price the complete intake separately.

Together the first and third designs have 168 and 288 direct Level 202 purchases respectively, each with a one-grant control. They use independent copies on the first/first/first and opposite/first/opposite settings. Each purchase matches the local balance through its actual cut, including after a missed forecast. Other prices follow from the balance and the tested purchase rule. Duplicate mountings count as controls.

Run `python -IBS transfer.py` here. Run `python -IB six_run.py` and `python -IB six_run.py --transfer` with native dependencies to repeat settlement and the offers. The SHA-256 digests of the decompressed archives are `269d4abdfd38f7ec0ed3c8d345826aa70edbee9e5cf0f39eb73a68513afb3bb9` and `c5279f4184a92c4bac3397010eb61f1c4e86ed213d2d2867d01efbea1432ed29`. Each setting stores only pages differing from the full blank after a byte comparison.
