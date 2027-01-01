# Can the receiver tell which sender was present?

**2 January 2027 · [OpenRSI PC-012616](https://openrsi.foundation/openrsi-physics/commons/p/PC-012616/) · Partial result.** The answer depends on which events contribute to a receiver record. We give a controlled three-region calculation for quantum temporal probabilities (QTP), then a separate observer test on [level-indexed repair](../../SPEC.md). The field calculation supplies a spacetime and a detector. The OPH calculation starts with local receipts.

## What the detector reports

The sender changes a coupling. A nearby device A stores a binary result and uses it to drive the field. A distant device B drives the field near the receiver. A and B share a random sign prepared beforehand. Neither communicates the local result to the other. Sum every sender and middle outcome, including the alternatives without a record. Compare the receiver bin, its no-click complement and the channel given a click.

| Reading | Consequence at leading receiver order |
|---|---|
| [Both field insertions confined to the receiver region](JOINT.md) | With causal apparatus evolution and a common background, all local sender choices give the same receiver record probabilities. A test of positivity on classical and qubit-controlled pulses also gives a sufficient support condition. |
| [Gaussian sampling of the same reported region](PULSES.md) | The signed change in a weighted density is $4\mu ab\,Q_σ(H,K)$. We give explicit strictly positive bounds on the overlap. Removing either drive or using independent signs kills the change. The sampler reaches into the causal future of A. |
| [Two momentum channels](PULSES.md#even-conditioning-on-a-click-can-distinguish-the-settings) | Compact pulses that leave no final free displacement change the two channel weights in opposite directions. The difference survives conditioning on a click. A positive joint table exists on these preparations with a specified background allocation. |
| [Dropping the sampling factors](PULSES.md#a-failed-probability-test-after-removing-the-sampling) | On a classical control the midpoint rule gives a subtracted density at most $-1/645922816$ in the stated normalization. This extension cannot define probabilities on the tested drives. |

The test goes beyond a comparison of field commutators. A bounded label for a record can include samples from outside that region. None of the contrasts shows that a receiver **confined** there can send or receive information across a spacelike interval. The physical support of a macroscopic record, the allowed decoherence windows and error bounds smaller than the contrast remain open for the general QTP problem. See [the exact hypotheses and earlier work](JOINT.md).

## What observers 9 and 12 can tell

**2a and 2b.** Use the [two stock-four experiments](../../experiments/four_body_field/contact_deadline/README.md) with three grants at station 1, one reserved tag and the other four tag bits held fixed. The source can set or withhold the reserved tag. All other stations follow their ordinary rules. The intermediate contacts remain in the history. The receiver ignores both of their outcomes. Each bracket below is a local journal entry. A credit counts incoming receipts at that station.

| Opening | Sender issue → A receipt | B issue → receiver receipt | Receiver credit at that receipt | First difference at the receiver |
|---|---|---|---:|---|
| 1879 | 10[233] → 15[218] | 4[235] → 9[220] | 109 | 9[224], credit 111 |
| 1901 | 1[256] → 2[246] | 15[225] → 12[232] | 115 | 12[234], credit 116 |

The source acts after 10[232] or 1[254]. In the second run 1[253] selects the receipt and the native callback follows the two-receipt batch. B's issue follows its own receipt 4[234] or 15[224]. Every comparison across the two chains in each row is unordered by the matched dependencies and spacelike in the [supplied fitted charts](../../experiments/four_body_field/triple-metric-summary.json). Agreement on the dependencies alone gives no duration or unique geometry.

In both runs A's received byte changes from 123 to 251. The complete receiver journals agree through 9[223] and 12[233]. Thus any reader restricted to those prefixes, including a randomized reader with the same conditional rule, has identical output distributions at either setting and for any mixture of them. The next receipt changes from 124 to 252 or 125 to 253. It distinguishes the settings perfectly. Every count is exact in the [archived journals](../../experiments/four_body_field/contact_deadline/books.json.gz).

Fix each original source cut and receiver receipt. Enumerating all pairs of intermediate receipts on four distinct stations with the two required orders and all cross comparisons unordered gives **57 and 30 placements**, on 18 and 27 different ordered station pairs. In all of them the A receipt changes and B's stays equal. In 57 and 15 placements respectively A's receipt precedes the first changed receiver entry. The remaining 15 on opening 1901 show why a changed intervening report alone does not establish the route of the later signal. These are placements on two experiments. There is no additional operation jointly acting on A and B.

## A calibration determined by two null readings

A receiver reporting a mark at credit $c$ might use data at $c,c+1,c+2$. Take the reserved tag on the three incoming packets in that order. The withheld windows are 000. In the armed runs the two disputed **starting credits** 109 and 115 give 001 and 011. The actual present marks are both zero. At 111 and 116 the window is 111 and the mark is one. At the shifted cuts 110 at 9 and 114 at 12 the windows exchange roles. These shifts check transfer of the local reader, with no spacetime claim at the new cuts.

* For a common classical mixture reading one of these offsets with probabilities $p_0,p_1,p_2$, let the two on-minus-off mark rates be $d_9,d_{12}$. Then $p_2=d_9$, $p_1=d_{12}-d_9$, and $p_0=1-d_{12}$. The two present-mark nulls force all weight onto the current receipt.
* Allow coherent cancellation in a common positive quadratic response $q(v)=\|v_0 b_0+v_1 b_1+v_2 b_2\|^2$ on these real tag windows. Every positive Hermitian matrix has this form. The first null forces $b_2=0$. The second then forces $b_1=0$. Unit response to 111 fixes $\|b_0\|=1$. Thus the unique response matrix on this domain is $\operatorname{diag}(1,0,0)$. Without the first null, scalar coefficients $(1,1,-1)$ fit 011 and 111 while changing 001. Without the second, $(0,1,0)$ fit 001 and 111 while changing 011.
* If $q(001)\le ε_9$ and $q(011)\le ε_{12}$, the trace on the two future coordinates is at most $ε_9+(\sqrt{ε_9}+\sqrt{ε_{12}})^2$. This is sharp by taking $b_2$ and $b_1+b_2$ in opposite directions at their norm limits and adjusting $b_0$ for 111. Equal errors give $5ε$. The same bound controls the response to every unit vector supported on those two coordinates.

The measured inputs are the **native present marks**. The two reader families are proposed descriptions of those same readings. Positivity, the three offsets, a common response across the cuts and use of the tag alone are assumptions. The records do not derive a quantum detector, the Born rule, or a microscopic QTP coupling. Nor do they distinguish readers with identical outputs that also consult other books. The ambiguity removed here is future sensitivity within the specified response classes. Even if a later drive restores a field or a reading, the observers can still compare the earlier receipts retained in these books.

## Replay

From this directory run `python3 -IBS native.py` and `python3 -IBS bounds.py`. [The first check](native.py) verifies archive digests, rematches the payments, tests both clocks and fitted intervals, counts placements and reads the shifted windows. [The second](bounds.py) checks the rational constants in the analytic estimates. The continuum derivations are in [the marginal proof](JOINT.md) and [the pulse calculation](PULSES.md). To reproduce the four native switch trials from cold use `python3 -B ../../experiments/four_body_field/contact_deadline/reacquire.py` with the model dependencies. The switch settings and funding are supplied. No global time coordinate is used to order OPH readings.
