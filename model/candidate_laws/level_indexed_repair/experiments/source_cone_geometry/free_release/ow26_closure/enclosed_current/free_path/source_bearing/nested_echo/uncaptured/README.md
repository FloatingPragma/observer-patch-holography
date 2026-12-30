# Can the clock leave the complete flight intact?

Observer 9’s original probe took door 0 and went first to observer 18. Its 36th transfer filled an empty working home at 329. When the lab paid the two clock budgets into the ordinary sphere, allowed every payment to run to completion, and used no collector withdrawals, the next launch took **door 2 to observer 2**. It ended at 357 after 30 transfers. The signed warm-up receipts predicted that first change before the science grant was released. [Registered protocol](PLAN.md) · [All 70 prospective readings](forecast.json) · [Held single-grant journals](held.json.gz)

| Cleared purchase before the identical launch | What the new probe did |
|---|---|
| No purchase, or one locally retained grant at a remote untouched home | Repeated the complete original route to 329. |
| 75 grants at 9 and 57 at 18, the two opening clock budgets | Changed its first issue at 9. |
| One grant at 272 | Repeated the first 35 transfers. At 272 it then paid 223 through door 1. |
| One grant already stored at the original catcher, 329 | Repeated all 36 original transfers, then paid once more and stopped at 388. |

All 70 held forecasts matched. Sixty-seven preparations produced a predicted fork, one continued through the original catcher and two reproduced the whole flight. The trial set includes 1, 3 and 12 grants at each of the 22 distinct original payers, separately, on the same bounded Level 202 opening. Both native service enumerations agreed. [Calibration purchases](calibration.json.gz) · [Independent comparison](read.py)

## Why knowing the original route decides the clean-clock test

Suppose a new grant repeats every numbered transfer to the same working vacancy after an ordinary cleared purchase. At each original payer the first science door must agree in both experiments. The intervening number of issues there is therefore a multiple of three. If a payer issued at all, it paid every door at least once, including the door to the next home on the path. That home started occupied and finishes settled. To pass on the extra work it must itself issue, and its turn must also be complete. Following the remaining visits, including any repeated homes, eventually places a grant at the old catcher. Once filled, a working station keeps at least one resident. The new probe would have to continue through it.

It follows that no original payer can have issued during such a warm-up. A grant reaching the original catcher also precludes the identical stop. Conversely, when a cleared unmarked purchase leaves every site on the route untouched, the subsequent single grant encounters the same numbered choices and the same terminal vacancy. These are finite statements about visible contacts, with no assumption about uniform clocks or propagation speed. The Lean theorem derives the necessary condition from local signed books, matched credits, the two ordered release paths and the observed vacancy. The reader checks the corresponding criterion against every held trial. [Checked finite implication](CleanRoute.lean)

This explains which premise the adjacent [two-clock measurement](../README.md) uses. Its laboratory collects the paid pilot deposits while retaining their journal entries. Simply allowing the same budgets to clear beforehand changes the flight being timed. The result covers ordinary prepayments on the route before launch. A clock that listens passively, or whose payments first reach a station after its last science visit, poses a different comparison. A permanent absorbing outlet also has a different terminal condition, as seen in the [finite whole-turn purchases](../../../work_range/whole_turns/README.md).

Run `python3 -IBS forecast.py` and `python3 -IBS read.py`. In the native environment, `python -IB acquire.py calibration` and `python -IB acquire.py held` reproduce both archives.
