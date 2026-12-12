# A two-station material reference for the charge test

**Both products now give the same return as their separate electric comparisons.** The partner can keep its label. There is no need to average away a disagreement between the two reports. One vacancy suffices, even while the stock travels in a coherent combination of both directions. The comparison tests integer shares on this apparatus. Its success still depends on which electric response the law assigns to each input.

[Design and choices](DESIGN.md) · [Exact path sums](routed.py) · [All readings](routing.json) · [Independent checks](test_routed.py)

## What the stations see

Use the [strict conversion](../../order_stabilizer/README.md) at A, owner 1569405423, and B, owner 1569405422. The apparatus uses A's **other** enrolled contact with C, owner 1569405421. The camera supplies the contacts at ranks 8 and 30. The replay uses the four strict production terms on fresh copies, each with probability ¼. B reports either 5, leaving A with the upper weak input U, or 4, leaving A with the lower input L. Keep both coin results for each report. A separate copy tests the unsplit double D against the same vacancy at C.

A and C first split the occupied order coherently. They perform the material program below, undo the split, and each writes down whether its address is occupied. Success means A occupied and C vacant. The [four-pulse comparison](../../primitive_character/DESIGN.md) found the right average over B's reports, but none of the 20,736 words agreed on both. When the occupied order controls the route through the material turns, the individual predictions agree.

| Home probability at A | U | L | D |
|---|---:|---:|---:|
| First program used with both entrances | ¼ | ¼ | 1 |
| Revised material comparison | 1 | ¼ | ¼ |
| Link phase alone, gain calibrated on D | 1 | ¼ | ¼ |
| Material and compensating link phase together | 1 | 1 | 1 |
| Together with the split order copied | ½ | ½ | ½ |

These are exact probabilities of a **commissioned detector**. The release supplies the stock operations, the electric writes and the recorded gateway geometry. The splitters, shared weak frame, turn programs and relative link phase are additional apparatus. No unused route record, intervening free evolution or uncompensated drive is allowed. The camera did not book this interferometer. The recorded ranks order comparisons and do not measure elapsed time.

## Reusing the same vacancy

Let $S$ be the registered full exchange with its reversible field translation and $F=(I+iS)/\sqrt2$. A [turn sequence](../CHART.md) at C has sign −1 on U and D, and +1 on L and vacancy. With the opposite signed lift the negative signs are on L and D. Denote these operations by $J_U,J_L$. On the corresponding input, the combination $R_j=F^\dagger J_j F$ exchanges the occupied address if its sign is negative. Indeed in the two order sectors, with $T$ the outward translation, that case gives

$$
R_j=\begin{pmatrix}0&iT^\dagger\\-iT&0\end{pmatrix}.
$$

The other case gives identity. Each $R_j$ is its own inverse on these stocks. In a program $R_j H R_j$ the two exchanges undo the displacement. This works for either entrance and any superposition of them. The intermediate site controls the action without being measured.

Use a positive $\pi/6$ pulse at a port and one at its antipode. This pair $H$ acts by $w=e^{-i\pi/6}$ on either weak input and $w^2$ on D. The vacancy stays fixed. For instance use the port at each end of A–C, 2 and 1 respectively, with its own antipode. The choice drops out because the weak projectors at opposite ports sum to identity.

Read each row from left to right. The numbers are exponents of $w$ in order U, L, D for the two **starting** addresses. All paths in a given entrance return to that entrance, including its starting field.

| Material operations | Start at A | Start at C | Difference A minus C |
|---|---|---|---|
| $R_U H_A^2 R_U$, then $R_L H_C^2 R_L$ | 0, 4, 4 | 4, 0, 4 | −4, 4, 0 |
| $H_A^2$, then $R_U H_A R_U$, then $R_L H_C R_L$ | 2, 4, 6 | 2, 0, 2 | 0, 4, 4 |

The first program works on a stock known to start at A. When C is simultaneously the other entrance of the comparison, D acquires the same phase both ways. The revised program succeeds on the **differences**. An extra stock or another vacancy is unnecessary. A common phase for each stock remains, so the revised program cannot replace the first one as an absolute gate on arbitrary coherent stock references.

## What the electric comparison tests

On each input write $x=f/f_D$ for its sharp outward link change on the A-to-C exchange divided by the nonzero double change. The latter is +3 raw units in the [parent replay](../../primitive_character/returns.json). Immediately after the first split, apply the link phase $e^{-i\theta x}$ relative to its opening. This is a coherent action on the C entrance. Reading and retaining the intermediate link value would erase interference. Next apply the revised program and undo the split. Put $r=0$ for U and $r=1$ for L and D. With $\theta=2\pi/3$ the home probability becomes

$$
P_{\rm home}=\frac{1+\cos[\theta(x-r)]}{2}.
$$

This follows by squaring the sum of the two complex amplitudes of magnitude ½ arriving at A. In a follow-up replace the material program by $J_L$ at A and recalibrate on the parent at $\theta=\pi$. The same formula applies there.

| Changes for U, L and D | Home rates for U, L at $2\pi/3$ | At $\pi$ |
|---|---|---|
| Registered (0, 3, 3) and doubled (0, 6, 6) | 1, 1 | 1, 1 |
| Reverse the weak labels (3, 0, 3) | ¼, ¼ | 0, 0 |
| Equal halves (3, 3, 6) | ¾, ¾ | ½, ½ |
| Quarters (3, 9, 12) | Both $(2+\sqrt3)/4$ | Both $(2+\sqrt2)/4$ |
| Excess of one unit on L (−3, 6, 3) | ¼, ¼ | 0, 0 |
| Reverse D alone (0, 3, −3) | 1, ¼ | 1, 1 |
| Alias (−9, 12, 3) | 1, 1 | 0, 0 |
| Alias (−18, 21, 3) | 1, 1 | 1, 1 |

The opposite-parent control breaks charge conservation in the strict conversion. It tests the signed decoder on the exchanges. The other variants conserve the parent in the two weak inputs. All variants keep the material programs and every material-only result fixed. Changing the lift and the two weak names together is a relabeling.

For any **real** sharp changes, certainty on each input at the first angle is equivalent to $x-r\in 3\mathbb Z$. The second gives $x-r\in 2\mathbb Z$. Together they give $x-r\in6\mathbb Z$. Thus these comparisons imply integrality individually, without assuming the two weak changes sum to the parent. They exclude either half and allow changes differing by six units. [Return balance](../../../experiments/return_balance/README.md) tests equality of the actual shifts without this phase ambiguity. A separate comparison of the full cut against its background is needed before attributing a transfer to an enclosed charge.

At the first angle a half is separated from certainty by ¼. For the tested quarters the gap is $(2-\sqrt3)/4$. Errors on the probabilities smaller than half the corresponding gap separate that control from the prediction. No positive tolerance excludes all real departures from an exact integer. The receipt uses integer amplitude counts over roots of unity for the named controls. A pair of numbers $[a,b]$ denotes $a+b\sqrt3$ for the first angle and $a+b\sqrt2$ for the second. The direct matrix tests use a numerical tolerance of $10^{-12}$. An early version used the wrong root table in the final half-turn projection. The separate analytic probability test caught the discrepancy and the saved rates use the corrected table.

## Does the shortest comparison select the electric unit?

Count only calls to $H$. For each call choose either station and surround it by either, both or neither of $R_U,R_L$, undoing them in reverse order. The eight possible differences are $(\pm1,\pm1,\pm2)$ with independent signs. Reversing $H$ adds no difference outside that list. These are actions, not a count of possible pulse compilations. Do not count the splitters or turns internal to the routers in this particular comparison.

Require D's phase exponent to be 4 and the weak exponents to sum to 4 modulo 12. That is the determinant test on the comparison. At two calls, **only (2,2) is possible**. Simply minimizing this actuation cost favours equal halves. If the two partner reports must also give distinct material return probabilities, four calls are necessary and sufficient. An odd number of calls gives D exponent 2 modulo 4, and at four calls each weak sum before reduction lies between −4 and 4 and is even. The only possibilities with distinct home probabilities are (0,4) and (4,0). The exhaustive comparison of 4,096 four-call sequences gives 30 of each type, 80 with (2,2) and five with (8,8).

These are two different design tasks. The additional demand of resolving the weak labels is meaningful for a detector. The law does not minimize this cost, demand these specific reference turns, or explain why the electric transfer must choose their comparison. The electric match is a result on the deployed write. It cannot by itself derive that write. In particular, making the minimum follow the desired answer would conflict with [the review of assigned charge](https://github.com/openwave-labs/openwave/pull/723#issuecomment-6920720626).

## Replay

Release 20261203-electric-seams-v1. The [run manifest](../../../../runs/manifest.json)
SHA-256 is <code>dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a</code>.
The [program](routed.py) compares the existing [chart](../chart.json),
[strict source](../../order_stabilizer/readings.json) and [parent](../../primitive_character/returns.json)
receipts. It needs no new archive read. From the research repository root run

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/port_reference/routing
python3 -B "$p/routed.py"
.venv/bin/python -B -m pytest -q "$p/test_routed.py"
~~~
