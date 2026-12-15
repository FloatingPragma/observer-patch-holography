# A sharp supplier can reverse the sign of the pulse cost

**The supplied bank can recover the net work of the two switches. It cannot independently select the energy of a charged line.** On the [ramp minimum](action_ramp.md), the unmetered switches return extra work after a pulse. Starting each store at a known sharp level gives the opposite answer.

[Calculated means](action_bank.json) · [Replay](action_bank.py) · [Sharp price tests](test_action_bank.py) · [Earlier spreading triple](../row_13/spread_bank.md)

## 2a · Stop after either switch

Take the [Level 4 pair](action_gaps.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Prepare level 3 with its writes before A. At 3031–3030 apply either sign of the nine-unit circulation on cut 5 during A, or omit it. The phase exp(∓iX/2), X=E₅/3, commutes with the A price. The electrical opening and closure cancel in net active price because this link waits. Keep the same exterior and count one or two continuing records through A or AB. Stop just after switching to B or back to A, with no intermediate readings. The following are simulated comparisons with supplied apparatus.

Use the [conserving switch](../row_13/switch_receiver.md) with one ladder per distinct **whole active price** at each matching. In angular units one rung of ladder e has price e. There are 16 A labels and 24 B labels. Use disjoint ladders, including a flag for a zero price if needed. Start B ladders at level 1. On every A ladder use either level 1 or the equal positive superposition of levels 1 and 2. Four levels 0…3 suffice.

With T_M raising the ladder of the present M price, the switch M→N acts as T_N† T_M. Raising refunds and lowering pays. Use compensated bank phases. The isometry on the occupied interior extends by exchange with its image in a new equal-cost matching flag, using a fresh flag at the second switch. In particular admit the reached boundary levels on the return. No shift leaves 0…3. Each free visit commutes with its own shift, so the intermediate B shifts cancel on the two-visit experiment.

**Record the initial mean bank price minus the final mean.** The initial mean is set by preparation. Do not read an initial coherent level. By conservation the loss equals the material price change including disturbance by the meter. For the final price expectation the last shift cancels. Raising distinct A ladders gives orthogonal states on the sharp bank. With the coherent bank the overlap is (1/2)²=1/4 because two ladders differ. Contributions within each equal-price block survive fully. Thus

    unmetered loss = 4 coherent loss − 3 sharp loss.

This reconstructs an ensemble mean. It gives no sharp work value for an unmeasured coherent history.

| Pulse minus blank, radians | Sharp | Coherent | Recovered | Direct unmetered |
|---|---:|---:|---:|---:|
| A→B | 0 | −.008395 | −.033579 | −.033579 |
| A→B→A | +.003606 | −.003221 | −.023700 | −.023700 |

Subtracting the first row from the second recovers +.009878 for the last switch alone. The pulse changes the **relative** loss. Even the sharp bank gains on both absolute two-switch trials. With absolute error .0001 per mean the raw contrasts cost .0002 each, the recovered ones .0014 each and the final switch alone .0028. This assumes calibrated rungs, controls and phases. Multiply by six for the registered work units.

## Why the first sharp result vanishes on every input

For g=π/4 and d=1/12 the A prices are 10d for a doubly occupied cell, or

    (11−2j)d + 2g + 2s √(g² + d²/4),   j=1…5,  s=−1,0,1

for two occupied cells j steps apart. The [two detuned turns](charged_action.md) have opposite detunings and equal splittings. The 16 prices are distinct, separated by more than .08. Thus a sharp meter removes coherence between different j, including j=0. Only the B exchange across cut 5 changes X. Whenever it acts nontrivially it changes the separation by one. No such term survives within an A price block. Every other term in the first endpoint price commutes with the pulse. This proves the zero and explains why a single sharp record fails.

## What is weighed?

On this pulse the [integrated phase rises by .274566](action_ramp.md). The bank measures a loss contrast of −.023700 after correction. The bank pays the two **changes** of active price. It neither adds the prices during motion nor measures the integrated phase. Its conservation rule already specifies the price at each stop. Supplying that rule and subtracting the blank cannot determine an absolute energy per lower. An independent physical test would have to calibrate what an actual receiver gains, including any work entering via controls or clocks, without declaring which proposed price it must conserve.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.action_bank"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_action_bank"
~~~
