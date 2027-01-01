# A reversible reading at a fixed contact

[Keeping both of H's answers](PAIRS.md) excludes an equal-rank interpretation of the second detector with a unitary step and full support after reading zero.

**2a and 2b · Level-indexed repair v0.1.** P checks whether F paid it. H checks whether its latest Y number stayed unchanged. After a two-unit command, H's second reading gives **14 yes answers out of 24** on the second placement. This is the [predicted 7/12](../../../calibration/modular/JOINT.md) at a contact fixed before either answer was known. Repeating the command restores the measured phase and a three-valued record at F in all **48** cases across the two placements.

[Prediction before collection](PLAN.md) · [New journals](books.json.gz) · [Controller](acquire.py) · [Independent payment replay](verify.py) · [Readings](response.py)

## Two preparations that look alike to P

Here is a comparison selected after the run. On the second bounded Level 202 placement, P is 1728332, H is 1728345 and D is 1727676. P counts its intakes from H, H counts receipts from P and D counts its own completed triples with intake. Match the direct payments in order. Call a payment from F at P **B** and no increase of the Y number at H **C**. H keeps Y registered in every trial.

Compare an equal mix of openings 21 and 51 with an equal mix of 33 and 51. Opening numbers specify the grants below. Each question uses copies with the same admissions. On both preparations, B and C agree and give yes half the time at contact 48. P's last four B readings, F's three-valued record and the two buyers' bills also have the same joint distribution.

| Action after 48 | B at 56, first mix | B at 56, second mix | C at 56, first mix | C at 56, second mix |
|---|---:|---:|---:|---:|
| Idle | 1/2 | 1/2 | 1/2 | 1/2 |
| One unit at F | 1 | 1/2 | 1/2 | 1/2 |
| Two units at Y | 1/2 | 1/2 | 1 | 1/2 |

For the last row the command chose the same two units at Y on **all three** openings. The alternatives thus differ at H while B remains fair. The first pulse in the middle row needs no feedback at all. After the respective second payments both mixes regain the original joint frequencies at 64.

For openings 21 and 33, P's entire ordinary payment words agree across intakes 28–64 on idle copies. After the one unit at F, P at 56 needs **86 versus 87** fresh units to buy 360 issues. With no pulse both purchases cost 87. The opening inputs can be distinguished in other ways. P's earlier words differ at 27 and H already holds numbers 35 and 36 at 48. The result is relative to the stated reference readings. It does not show that the two complete histories were indistinguishable or that the phase requires a quantum explanation.

## How the command works

Use the [same two placements](../../../PLAN.md). Start P, H and D with 321 units apiece, S, X, F and Y with one apiece. Use zero initial hands and masks. In opening $gk$, give F $g$ units after F's eighth receipt from P. At 24 give F and Y respectively $3-k$ and $k-1$. Take all eight values of $g$ from zero and all three values of $k$ from one, once per placement. This is an equal census.

F can choose the next division using its own book.

1. In the last four groups, including the current one, find the only group in which F did not pay P. Let $r=0$ for the current group or 1, 2, 3 for the first, second or third of the preceding three in chronological order.
2. Over the last eight complete groups subtract the number of receipts from the number of issues. Call the difference $e$. At the two ends F has spent its excess, so $e$ is the previous grant to F. Read $k=3-e$.
3. If $r>0$ take $j=r$. Otherwise take $j=4-k$. The laboratory now gives F and Y respectively $3-j$ and $j-1$ units. The total is always two. No history from H or P enters that decision.

Apply the rule at 32 and 40 to prepare the inputs. At 48 start the test, then apply the same rule again at 56. Neither invocation gets to see the previous grant label. Every read depends on delivered entries. The funding, permission to divide it, preparation weights and purchase apparatus are supplied.

**Controls.** Give two units apiece to F and Y together after 48 or delay all four until just after the reading at 64. For the separate one-unit question give F one at 48, then F one and Y two at 56. Thus every arm has the same total grants at each station after 64. The grant schedule uses F's P receipts, while the readouts use P's and H's own books. Service limits locate these comparisons only.

## Why the measured memory matters

In the [eight-position response](../../../wheel.py) let $a$ denote the position on the fast cycle. P and H identify it jointly from the last four B,C pairs at the test contacts. P's B strip alone gives four patterns, with two positions each. After the single F grant, the position advances by one and the two positions in each pair give **different** B strips. A further advance of seven restores the original position.

The general [balance rule](../../../../../../COUNTS.md) gives one unit of advance per F grant and three per Y grant modulo eight. Thus $j$ advances the position by $(3-j)+3(j-1)=2j$ after the transient. The next eight ordinary groups contribute sixteen, zero modulo eight. A missed payment therefore moves to $r'=r-j$ modulo four. F's new label is $k'=j$. The [reader](read.py) and [response check](response.py) verify these forecasts from the journals, including the return to the cycle.

At 32 all 24 position and label combinations occur. When $r>0$ the first action ignores the old label. The preparation therefore loses information. From 40 onward the occupied combinations satisfy either $r=0$ with any label or $r>0$ with $k=4-r$. There are twelve. On this set the command pairs a miss carrying label $r$ with the position whose miss is $r$ steps away and whose label is $4-r$, within the same parity of the cycle. A second application adds the complementary advance and restores the input. Forgetting the label at a miss would merge three cases with different inverses. This is the measured memory that the [smaller census lacked](../FLIP.md).

At 48 each of the six B-high combinations occurs three times and each B-low combination once. These weights follow from counting the 24 opening choices after the preparation. Each pair exchanges weights under the command. Hence the 00 and 01 counts must triple, and 10 and 11 must divide by three.

| P | B,C at 48 in order 00, 01, 10, 11 | At 49 | At 56 | At 64 |
|---|---|---|---|---|
| 662994 | 0, 6, 6, 12 | 0, 0, 6, 18 | 0, 18, 2, 4 | 0, 6, 6, 12 |
| 1728332 | 3, 3, 3, 15 | 0, 0, 6, 18 | 9, 9, 1, 5 | 3, 3, 3, 15 |

The immediate test **fails** as a flip. Every B is high at 49. H's next number agrees with idle on every trial. P sends it before the response to the grant can reach H. The later test at 56 was specified in advance and retains every trial. A [variable delay](../FLIP.md) had previously reproduced those frequencies by choosing the contact.

## What has been reversed?

At 64 every tested position and label is restored under the double command. From that cut through settlement every payment suffix and both registered mark suffixes coincide with the equal-budget control that spent all four units at 48. The one-unit question followed by its complement gives the same continuation. Compared with idle at 64, H holds **one extra Y credit** and P and D each need **one fewer grant** on the purchase copies. The observers retain the intervention in their histories.

An optional matrix description assigns one basis vector to each of the twelve answers and places the observed weights on the diagonal of $\sigma$. Map each low vector to its high partner by $E$ and annihilate the high vectors. Then $\sigma E=3E\sigma$ and $E+E^\dagger$ represents the measured permutation. This supplies a finite example of the ratio in the [modular test](../../../calibration/modular/JOINT.md). Reversible classical bookkeeping already explains every frequency here. The matrix description introduces off-diagonal amplitudes. Their physical preparation, continuous dynamics and coherent interference remain open. The first placement still lacks a 00 cell, as in the earlier comparison.

## Replay

Run `python3 -IBS response.py` for the measured tables and `python3 -IBS read.py` for the independent replay of **3,734,728 transfers** and 768 paired purchase checks. The [native collection](acquire.py) in the [earlier environment](../../../README.md#replay) runs with `python3 -IBu acquire.py`. Both service enumerations agreed on every payment history and registration across the 192 trials.
