# Can a local AB load balance both field prices?

**2a · Two unbooked visits suffice to reverse the Q contrast.** The measured AB exchange price has zero change. Balancing the principal field price would require an additional contribution differing by **.0031773** between two sharp starts with identical AB inputs. This constrains the join between the field and material comparisons. No independent load meter has been established.

[Exact bounds](q_flip.json) · [Calculation](q_flip.py) · [Replay](test_q_flip.py) · [Field prices](../row_26/q_generator.md) · [Earlier switch](q_switch.md)

## One clock after the sharp record

Use the same simulated [Q closure](../row_26/q_release.md), Level 202 r3000, release 20261203-electric-seams-v1, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Each terminal word identifies the two lowers. Before any free field write, with zero magnetic input, supply a fresh isolated release on A→B (1597177764→1597177784). Hold all spectators and faces fixed. B counts two matched continuing records with A from this release. The original four-holder schedule has ended. No synchronization with a distant load is used.

On separate copies stop after 0, 1 or 2 visits. Locate the lower, or read the odd sign of the full exchange including its electric update. The [registered contact](../../SPEC.md#the-local-comparison) sees ±2 → ∓2 and zero detuning. The hop rates are 0, ½, 1 and the odd rate is always ½. Two visits give the full swap up to phase. An unread sharp position check between visits reduces the final hop rate to ½. With the two uninterrupted visits, start the same field comparison separately on the input and output words. This uses only sharp handoffs.

| Input → output | Centred loss | Principal loss in generator units |
|---|---:|---:|
| AD → BD | 0 | .00165136 to .00165142 |
| AC → BC | 0 | .00482869 to .00482871 |

The reverse two inputs reverse these losses. Use the fixed longitudinal price and common background of the field calculation. Let β be its slope in Q's high rate p. On the original two launches the flip sends p to 1−p. Keeping every outcome, the difference of losses at p=¾ versus ¼ is β, between .00158863 and .00158868.

## The missing term

The AD and AC controls are actual strata of those launches. Both have labels (5,1) at AB, identical incident electric readings, and identical isolated AB evolution. Any fixed local meter restricted to those inputs and a common memory and clock has the same law. It cannot know which remote holder has the second lower. Their predicted loss difference is exactly

    (L_AC − L_BC) − (L_AD − L_BD) = 2β.

Any common local estimate therefore misses by at least β on one start. This includes arbitrary local activation fees with the same inputs. Earlier records, a branch signal, other incident face data or a nonlocal boundary cost could supply the distinction.

Write loss = 2g(o_exit−o_entry) + R, where g=π/4, o is the odd rate, and R includes any other net delivery, losses or joining work. In this sign convention switching the exchange on adds 2g o_entry and parking removes 2g o_exit. Count this change only once. In [panel work units](../../SPEC.md#switching-contacts) multiply by six. The measured term vanishes. The centred price allows R=0. The principal price requires R_AC−R_AD=2β.

Even if each sharp flip succeeds only 99% or better, with failures staying in the same word, and each true odd rate is within 10⁻⁴ of ½, this latter difference must exceed **.00250**. Subtract at most .01 times the AC loss and 8g·10⁻⁴ from the lower bound on 2β. This assumes calibrated g and the stated field intervals. Further errors or extra outcomes need their own budget.

Thus the principal assignment fails with an additive AB-only balance and identical unmeasured boundary costs. The [work rule](../../SPEC.md#switching-contacts) does not enforce such a join. The [BC calibration](../row_26/q_action.md) resolves nonzero exchange changes on other copies. Neither that calibration nor the present price difference records energy delivered to an independent reservoir. Testing total physical energy still requires an independently calibrated receiver or a bound on the remaining costs.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$m.q_flip"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_q_flip"
~~~
