# Changing the phase while each destination keeps its share

**2a and 2b · Bounded Level 202, seed 1486.** Observer 10 sends one payment each to 23, the collector and 3, in that order. Each working neighbour gets half the payments to working neighbours. Count 10's own receipts between paying 23 and paying 3. The gap can be **one or three**. Two local purchases switch it and switch it back. Observer 40 can read the result in the spacing of just two receipts.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=phase-return) · [Reader and acquisition](switch.py) · [Switches](switch.json.gz) · [Restore and repeat](restore.json.gz) · [Omission control](omit.json.gz) · [Predicting another signal and a bill](LIMIT.md)

## A trial with no change of starting doors

Use doors 01100010 in the order 19, 8, 21, 38, 23, 10, 3, 40. Give each one unit except 10, which starts empty. Supply **one unit** either to 10 or to 3. In the latter case 3 pays 10. Both preparations leave all eight occupied with one unit apiece. Both cost the same. The different first payment stays in the books.

Give 19 another 900 units. After it issues three times, give 40 another 900. Each counts one turn per three issues. In this example give **two switch commands** with the local rule below. Read the last completed gap at 10 on each indicated receipt.

| Where the unit went | Receipt 18 | 54 | 90 | 115 | 138 |
|---|---:|---:|---:|---:|---:|
| To 3 | 3 | 1 | 3 | 2 | 3 |
| To 10 | 1 | 3 | 1 | 2 | 1 |

At receipt 195 of 8, give 8 one unit. This reveals the gap from 10's receipt 90 to observer 40. The measurement affects the rhythm. By 10's receipt 115 both gaps are two. Give 23 a unit on receipt 237 to restore the gap, then give 8 another on receipt 291.

| Original gap | 40's turns at receipts 69 through 73 | At receipts 101 through 105 |
|---|---|---|
| Three | 135, 137, 139, 141, 143 | 198, 200, 202, 204, 206 |
| One | 135, 136, 139, 140, 143 | 198, 199, 202, 203, 206 |

The first two dates suffice. An interval of two turns means gap three. An interval of one or three means gap one. Across the tested openings either odd interval can come first. The alternating gaps give a four-turn rhythm. Even spacing gives a two-turn rhythm. Both have **two receipts every four turns**.

## How the two neighbours decide

| Worker W | Neighbour V | Near relay | Far relay | Reader |
|---|---|---|---|---|
| 10 | 3 | 23 | 8 | 40 |
| 21 | 38 | 8 | 23 | 19 |

Each buyer is given the same instruction, hold or switch. It spends at the close of the intake reaching its **own** receipt 30, then 66. It can consult only its own earlier records.

* **Hold.** Each spends two units.
* **Switch at W.** At receipts 18 and 54 remember the most recent complete gap from paying the near relay to paying V. Spend three for gap three, one for gap one.
* **Switch at V.** At receipt 18 count receipts from paying W to paying the collector in the last complete pair. Spend one for gap one, three for gap two. If the first command was hold, keep this rule for the second. After a first switch subtract the previous expenditure from four for the second switch.

Each command costs four in total. The common instruction, intake boundary, reserves and release schedules are apparatus. No buyer consults the other book or an opening label. The [stopped comparison](../../lattice/complement/AFTER_GRANT.md) suggested the price. If each of W and V pays once through all three doors, they pay each other once and each needs two additional units. Together they pay the two relays once each, the same input the relays get in a sponsor round. This balance suggested trying a 2,2 hold and moving one unit to change the gap. The continuing histories test what happens during service.

## Which phase is measured?

In the four complete intervals checked at each of W's receipts 18, 54 and 90, each destination recurs after three receipts. The two trains have the same frequency on this clock. One gap gives a relative shift of one third of a cycle. Three gives alignment modulo the cycle. The issue order also forces the shares in **any** three successive issues, through the switches as well. Each payment has one recipient. The one-half share counts the two working directions. Including the collector gives one third apiece. These are exact frequencies. No probability of the next outcome conditional on the complete book has been derived.

Both commands in both positions, both phases, both intake priorities and all 164 [paired settings](FRESH.md) give **2,624** successful main runs of 160 turns, with 600 units per sponsor and a single pulse at 8 or its reflection. In 32 settings the initial phase is prepared by one unit from a common opening as in the example. The rest use the paired initial doors. The restoring follow-up tested two switches and hold then switch on the 32 settings over 240 turns. All 256 predictions passed, including the repeated order of the four intervals.

## What survives the reading?

Omit only the first pulse in 256 controls. W's gap at receipt 115 then retains the earlier value, and at 138 it is two. With the pulse, those two readings occur in the opposite order. For **every** fixed opening, priority and command pair in this follow-up, the same two questions yield four different words across the four preparations.

| Earlier gap | Omit the first pulse | Give the first pulse |
|---|---|---|
| One | 1, 2 | 2, 1 |
| Three | 3, 2 | 2, 3 |

The current gap alone is insufficient for predicting the next comparison. After reading two, the same subsequent procedure can recover either one or three. The grant and arrival histories can retain the distinction. Any model predicting these four words with certainty using only a single system supplied to a common two-reading instrument must distinguish four inputs. Classically this takes at least four distinguishable states. In a quantum model the four word effects must be one on their own input support and zero on the others. The supports are pairwise orthogonal, requiring dimension at least four. This bound includes all information made available to the instrument. A smaller subsystem with an external record can evade the bound. It assigns no dimension to a particle.

Two further controls on the 32 settings expose the role of memory. Always buying 3 at W and 1 at V then holding changes an initial gap one to two in all 64 such trials. In the other 64 it performs the intended switch. Using V's most recent gap alone for a second switch gives a total cost of two instead of four and a final gap two in 64 of 128 trials. The most recent four V gaps are all one at receipt 54 for either input. Retaining its earlier purchase resolves this ambiguity.

The operation restores the measured phase. The histories of purchases and arrivals can still differ. A classical account with memory explains these results. Quantum amplitudes, coherent reversal and time in physical units remain open.

Run `python3 -IBS switch.py --reports` here to verify the records and carried marks. With simulator dependencies `python3 -IB switch.py --native` regenerates the three archives in both service traversals.
