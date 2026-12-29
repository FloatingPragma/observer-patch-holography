# Can the receiving stations identify the emitter by spending its work? [OW-01, OW-20]

**Yes, for the three assayed source preparations on this opening.** The same receiver comparison can give a negative, zero or positive reading in task units. Another comparison, calibrated with the same reference payment, gives a different assignment. The choice between the meters can be made **after the emitter has paid**. This locates the apparent polarity in a measurement of where the work went. [Observer books](books.json.gz) · [Held doses](held-books.json.gz) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=emitter-work)

### What the three neighbours measure

**2a and 2b.** On bounded Level 202, T = 32676884 starts at the one-resident cut of the earlier measurement. O = 32676887 has independently distinguished the three source signs on its own clock. We reproduced the paid discharge on both the donor-fed and directly loaded preparations. A = 32676979 or B = 32676891 makes complete turns. Each turn delivers one input to T. In the signal trial T pays until refusal. Its paired blank receives the same donations and holds T closed. The terminal tests start from copies taken after that choice. [Sign measurement](../../../experiments/particle_identification/joint/target_sign/transport/interference/retained/readiness/README.md) · [Protocol](PLAN.md)

Each terminal counts how many ordinary tasks it can pay between two receipts from its own pilot. Only the selected terminal is allowed to spend in that interval. Use its paid count in the signal trial minus its count in the matched blank. This removes the opening marker's funding and the donor's own costs. With T shuttered, calibrate the meter by inserting one or two independent pilot payments before its window. They raise the count by exactly one and two respectively. In particular, one extra unit at O gives the same negative unit in both comparisons below. All work changes are measured on matched copies, with the same local clock convention and total readout funding. [Acquisition](acquire.py) · [Independent two-ended reader](read.py)

| Initial sign at T | A minus O, one emitted unit | B minus O, one emitted unit | The same two comparisons after two units |
|---|---:|---:|---|
| −1 | −1 | −1 | −1, 0 |
| 0 | 0 | +1 | +1, +1 |
| +1 | +1 | 0 | 0, −1 |

Call the first two columns of measurements P and Q. One issue leaves a spendable unit at O, B or A, respectively. The next issue follows the cyclic door order A → O → B → A. Thus two issues predict the contrasts (Q, Q − P). Three issues add one paid task at every terminal and give zero in both comparisons, although the full work has arrived. For the 864 held meter windows at doses four through six, the calibrated contrasts repeat the one- through three-unit results. Both donation routes, both source preparations and both receiving priorities pass, and the physical collars of widths five and nine reproduce the same journals. The 1,152 initial and 864 held windows are deterministic checks on this preparation. [Finite implication](TerminalWork.lean)

**What can be inferred about a mixture?** With one emitted unit, the extra work sums to one. Hence its fractions at O, B and A are respectively (1 − P − Q)/3, (1 − P + 2Q)/3 and (1 + 2P − Q)/3. Each terminal was read on a separate matched copy. In a specified enrollment with sign proportions 2:3:5, the mean work contrasts recover 1/5, 3/10 and 1/2. The preparation weights are supplied. An unknown mixture requires the same enrollment at the different meters.

### The electric interpretation

A common scalar source read with two constant gains and arbitrary meter offsets would give proportional columns after subtraction of the neutral reference. Instead the negative and positive rows become (−1, −2) and (+1, −1). Their determinant is **3**. Even the signs of the four entries suffice to exclude that factorization. An independent unit at a single common reference port can calibrate work gain while leaving the two meters sensitive to different aspects of the source. The target receives the same drive before either readout on every matched pair. Neither choice at the terminals can have supplied an earlier force on T. [Rank test](TerminalWork.lean) · [Fixed incident contact control](../../../experiments/particle_identification/joint/target_sign/transport/interference/retained/readiness/ingress/README.md)

To assign electric charge, reverse an independently measured electric exposure *at T before its response*, tag the same target, and compare a signed mechanical impulse or phase with a reference of known electric charge. Hold a second strength out and test the neutral preparation alongside the signed pair. The present work meter can identify which source setting was used and check delivery losses independently of that charge measurement. OW-01 still requires coverage of isolatable products and OW-20 requires physical range and an unfitted force strength. [One charge standard](../../charge/coverage/TURN.md) · [Counter-impulse test](../../../experiments/particle_identification/joint/counterforce/README.md)

Run `python3 -IBS read.py` and `python3 -IBS replay.py` from this directory. With the repository simulator dependencies, `python3 -IB acquire.py` and `python3 -IB acquire.py --held` reproduce the two archives.
