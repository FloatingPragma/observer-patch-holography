# Can P detect D separately from its partner? · OW-01, OW-12

**Yes, as a change in a three-valued count.** On the Level 202 optical release, P can tell when D receives its first payment while T retains the earlier deposit. Three of P's seven hits arrive three slots earlier. D cancels T on one probe. A second probe gives a different answer. A full turn at B, the worker that paid both, selects the first reading if its third payment has zero weight. The [independent contact calibration](../../../../../experiments/particle_identification/charge/README.md#why-the-source-reading-survives) confirms that condition for the protected count.

This is level-indexed repair v0.1 with a supplied measuring device. The final law remains open. The three values do not establish a physical colour-centre phase or set an electron unit. [Plan and timing of predictions](PLAN.md) · [Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=optical-product)

## 2a · Learn from T and M, then ask about D

Follow the [same unpumped flight](../../../../../experiments/particle_identification/photon/charged_target/converted_pair/STAR.md) from 1940. At each cut make fresh copies. Hold the exterior of the seven workers C,T,M,Z,N,D,W. Give each worker one priming grant and clear the seven. Fund one further grant at W per test, clearing again. Three pilot payments at K produce one closing receipt at listener P (32674317). P records a hit from Z or a gap before each close. There is no shared duration. [New paid probes](acquire.py) · [Raw P books](books.json.gz)

P hears seven hits in 105 closures, then the same word again. Ignore which slot comes first. On a dark opening vary just T and M. Number the six circular patterns 1 to 6 by sorting their least forward rotations with a gap before a hit.

| Extra M grants | 0 at T | 1 at T | 2 at T | 3 at T |
|---|---:|---:|---:|---:|
| 0 | 6 | 1 | 2 | 6 |
| 1 | 5 | 2 | 3 | 5 |
| 2 | 4 | 6 | 5 | 4 |

Require one more T grant to have a definite effect on the retained reading. Pattern 2 can lead to either 6 or 3. Pattern 6 can lead to 1 or 5. Pattern 5 can lead to 2 or 4. The finest possible reading therefore has three classes. From the blank they are {6,3}, {1,5}, {2,4}. T cycles them. Call the steps 0, +1, −1. Neither the number of classes nor a gain for D went into the grouping.

The [reader](read.py) checks all 2,187 settings of the seven ready doors after priming. The 630 distinct words with a marked start reduce to the six circular patterns. Each additional grant at T, M or Z advances the class, D reverses it and C, N and W leave it unchanged. The twelve training preparations alone give the grouping. The full enumeration checks its extension.

## 2b · Isolate the change before D pays

The [original prefix and price assays](../../../../../experiments/particle_identification/photon/charged_target/converted_pair/paired_star.json.gz) match at every cut, on both circulation senses and both collars. Compare the two middle rows. Of the seven, only D changes its holding or next door. It now holds two units and can spend once. P's hits count from one.

| Event on the released flight | W probe, hit slots | W reading | D probe, hit slots | D reading |
|---|---|---:|---|---:|
| Opening | 3 21 31 49 62 80 98 | 0 | 2 20 33 51 61 79 97 | 0 |
| T has paid back B | 3 13 31 49 62 80 98 | +1 | 2 15 33 51 61 79 97 | +1 |
| B has paid D | 3 13 31 49 59 77 95 | 0 | 1 14 32 50 60 78 96 | +1 |
| D has paid N | 3 13 31 49 59 77 95 | 0 | 1 14 32 50 60 78 96 | +1 |

The second probe funds D instead of W and learns its own classes by the same rule. The D receipt advances every hit by one slot. Marking the first slot resolves it. Forgetting that mark loses the difference. On the two probes D and W exchange roles. Varying their grants from zero through two produces **all nine pairs of readings**. No relabelling makes the two instruments equivalent.

Bypassing T gives (−1,0) relative to the opening. An initially vacant D gives the same changes as the ordinary pair, measured from its own opening. A local B launch and direct T,D funding each reproduce both complete P books at D on the ordinary flight. Neither the origin of the pulse nor the number of particles follows from these books. This test isolates a difference between preparations on matched copies. It supplies no coherent operation on D alone.

## Which reading includes B?

Hold the seven workers and let B spend three grants. T, D and 32676874 each record a first credit. B returns to its original holding and ready door. On matched copies add the nine D,W preparations after that turn and compare with the same preparations without the turn. In units modulo three the readings change by

$$ (a,b)\longmapsto(a,b+1) . $$

This holds on every pair. Any function of the two readings unchanged by this turn must therefore depend on the W reading alone. This includes nonlinear functions. Invariance is necessary for an additive count modulo three that includes B's holding and door and ignores the outside recipient. Giving 32676874 a weight of −1 instead would balance the D probe at this turn. [Two adjacent payers](turns.py) · [Receipts and prices](turns.json.gz) · [Independent check](extension.py)

**Control at X.** Prime vacant X (32676889) once. Its full turn delivers to 32676876, D and 32676866. X restores its own price and door, yet the W reading falls by one. The independent 36-site contact solution assigns +1 to 32676866 and zero to 32676876. It assigns zero to B's outside recipient. The lost step at X is accounted for at the omitted receiver. The same solution reproduces the W reading on all seven-worker settings, including the door offsets and the two steps added in total by priming. P reads the seven workers' contribution. The [protection theorem](../../../../../experiments/particle_identification/charge/neighbourhood/panels/README.md#1--why-three-answers-exhaust-the-class) applies to the **complete** account, with its own exterior-grant and settled-record hypotheses.

**After D pays.** Two [short inquiries](PAYOUT.md) separate a retained +2 from −1 on the signed instrument. The [ten-worker comparison](LIFT.md) also tightens the bound on K and J if their signed readings reduce to the independently calibrated residues. [Payout replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=optical-payout)

**When D pays X.** L and T recover [one integer in two settings](catch/README.md). X reads 3, D reads 1 and B reads 0. A single listener can mistake two equal responses for X. The two listeners exclude that equality on the measured instrument.

## Which physical premise is still needed?

The [Lean check](OpticalTurn.lean) concerns any additive turn with grounded outlets satisfying the seven complete-turn balances. A blank W and a blank T,D pair force $3d=0$, $t=z=-d$, $m=2d$ and $c=n=0$. The trivial turn also satisfies these equations. P establishes a nontrivial solution **for the count**. Its M and T steps coincide, even though the [signed exit instrument](../../../../../experiments/particle_identification/photon/charged_target/converted_pair/JOINED.md) separates −2 from +1.

On the proposed matter representation a calibrated full electric turn on D, with T untouched, distinguishes a sharp −1/3 from −1 in electron units. An ideal aligned two-arm test predicts bright fractions ¼ and 1. A pure colour-centre action also separates nonzero from zero triality under the [central relation](../README.md). A joint T,D test can give a blank on both assignments. The [dated order record](../../../../../experiments/particle_identification/photon/charged_target/converted_pair/ORDER.md) distinguishes which neighbour acted first. Whether those commands implement the required coherent action remains open. OW-01 still needs coverage of independently isolatable products. OW-12 needs the fractional electric response and its composition into the observed charge.

Run `python3 -IBS read.py` to verify all four [replay frames](replay.json), controls and older paired-star records. With the native dependencies run `python3 -IB acquire.py` and `python3 -IB turns.py` to repeat both collars. From the repository's Lean directory run `lake env lean /absolute/path/to/OpticalTurn.lean`.
