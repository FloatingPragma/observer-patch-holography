# Three circuit detections compared on the terminal pilot

**The third detection on the released circuit has transferred bracketing labels 8 and 9 on terminal X’s independent pilot clock for both original receiver priorities.** Reversing X’s receipt priority alone changed the prediction to **7–8** or **9–10**, depending on the priority at the circuit detector. Both held predictions succeeded for the positive and neutral launches. Removing the pilot payments recovers every original science ticket. [Forecast recorded before the mixed-priority acquisitions](HELD.md) · [Held books](held.json.gz)

## 2a and 2b · How C and X compare their records

Use the [three-visit release](../README.md). A single grant launches a surplus from the positive or neutral donor. Detector C = 32676893 receives it from 32676894, 32676868 and 32676882; two opposite six-contact laps separate the three receipts. Terminal X = 32676889 captures the seventeenth science payment. The source receives no new grant during the flight.

Two motors have separate funding. For every full turn, L = 32676876 pays X and its other two neighbours. X counts L’s payments on its own book. This is the actual payer, terminal and three-door graduation of the [marked optical X clock](../../../energy/rest_pair/optical_x/two_analysers/phase_at_fixed_marks/clock/README.md). The circuit release, clock start and number of funded turns here are different.

N = 32676894 neighbours **both C and X**. Each complete N turn pays both, as well as 32676891. C and X match the two **distinct** receipts to the same numbered turn in N’s book. First both motors pay a reference turn before donor admission. N has one more full turn funded at admission. When N makes its first isolated science payment to C, six further full turns are funded there. L runs throughout from a separate budget. The apparatus retires each pilot contribution at its signed receipt before the payee can spend it. A full N turn restores its payout door. The replay compares every science issue, incoming slot, payload and receiving order with a pilot-free copy.

At C, find the common N markers on either side of the science receipt. At X, identify their matching copies and count the L payments already recorded before each. If the final shared marker precedes C’s third visit, the subsequent C→N→X science payment gives the terminal closing label. Entries are inclusive **marker labels** under this transfer convention. Matching a paid N turn does not date its two recipients as simultaneous.

| Receiving order at C / X | First C visit | Second C visit | Third C visit |
|---|---:|---:|---:|
| Ascending / ascending | 2–4 | 5–6 | 8–9 |
| Reversed / reversed | 1–3 | 5–6 | 8–9 |
| Ascending / reversed, held | 1–3 | 4–5 | 7–8 |
| Reversed / ascending, held | 2–4 | 6–7 | 9–10 |

**How the first lap predicts the third bracket.** At X, the first two complete N turns after C’s first detection establish the increment of one L label per shared marker. The first six-contact lap contains three complete N rounds. The reverse lap also consists of six paid transfers by a single surplus while the separately funded N motor has three rounds left. It can pay once on each alternating eligible visit. The incoming science payers at C on visits two and three have the same priority relative to N. The preceding common-marker number therefore increases by three. The two early X labels convert that predicted marker number to the lower label in the last column. Its next label comes from the next shared marker or the causal closing ticket at X. The held tests changed X alone and purchased new independent pilot-free references for both sources. [Reader and receipt checks](read.py)

## What the controls resolve

Withhold N’s funding and X still records its thirteen L payments. C still records the three science visits, but has no common N marker to transfer their dates. Shorten the post-detection motor to three turns and the third visit is bracketed only by labels four graduations apart. Open the earlier gap and C receives only once, even though the full N and L clocks run. Allow the pilot work delivered at X to enter service and extra payments appear in the science books. Both spilled runs fail the transfer check.

The first visit remains unresolved across two terminal graduations. The other entries establish a more precise comparison on this controlled guide. They leave propagation offsets between C and X and the conversion to a proper duration open. The signs of the donors give identical dates; the clock resolves the recurrent payments without identifying them as equal phases of an electromagnetic excitation.

Run `python3 -IBS read.py` to score the [original-priority controls](books.json.gz) and [held books](held.json.gz). In the project environment, `python -IB acquire.py` regenerates both archives at collar widths five and nine. Add `--held` to check the held archive alone. [Native acquisition](acquire.py) · [Calibration plan](PLAN.md)
