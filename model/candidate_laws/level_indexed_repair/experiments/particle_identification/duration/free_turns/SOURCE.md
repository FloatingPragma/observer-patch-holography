# Two returns on the weighed source at observer 12

**Observer 12 can compare the moving source with a free reference in the same release.** After one supplied move from 31 to 69, both returns arrive in one intake. All 32 original transfers still occur in local order. The [earlier records](SOURCE_TIME.md) give the source interval as five round trips under a repeatable delay model. That comparison includes handling. It leaves physical proper time and inertial mass open.

This is level-indexed repair v0.1, bounded Level 202, seed 1477, on the [weighed q97 opening](SOURCE_PLAN.md). The final law remains open. Start with the same settled purchase of five grants at 5 and six at 12. On separate copies buy one or two grants at 27 at local entry 220. No controller acts between that purchase and clearance. A grant on the original single flight saves one job's worth of funding at each of three separate assays. The joint trial compares contacts. It does not repeat those assays.

## 2a · What 12 records

From its first receipt from 27 at credit 161, observer 12 pays 5. The source returns through 5 after the following ten transfers.

    12 → 5 → 0 → 7 → 0 → 3 → 10 → 3 → 0 → 5 → 12

At launch 27 paid 12 and then 44 in one burst. For the matched reference the second branch runs through

    27 → 44 → 69 → 96 → 71 → 96 → 69 → 44 → 27 → 46 → 27 → 12.

The arms use different intermediate stations. Read the next four entries at 12. An intake consists of consecutive receipts. With two extra grants, one resident at 12 and uninterrupted service, a later intake requires an intervening payment.

| Move from 31 to | Setup transfers | Reference transfers | Four entries at 12 | Original transfers retained in order |
|---|---:|---:|---|---:|
| 44 | 29 | 5 | from 27, pay 25, from 5, pay 27 | 11 |
| 69 | 28 | 11 | from 5, from 27, pay 25, pay 27 | 32 |
| 98 | 27 | 13 | from 5, pay 25, from 27, pay 27 | 26 |

**Forecast check.** The [move forecast](MOVE_PLAN.md) got the matched route, balance restoration and arrival classes right. The match took 28 setup transfers. We had predicted 29. The early control first returns to 12, then passes through 25. Observer 10 receives from 3 and 25 together. Its first issue pays 3. Either receipt could fund that issue.

On all three preparations, buying only one grant reproduced every original entry. With two grants, observer 207 still received exactly once from 162 on each. Its testimony alone misses the differences in the table. To check a projection, match each issue with the receipt of the same ordinal on its directed link. Take the earliest matching pair later than both local cuts, and advance both cuts. Any later choice leaves a subset of the options. This proves the prefix counts. Even in the match the receipts from 5 and 27 could trade which one funds 25. No individual stock identity is required or established.

## 1 · What it costs to set the reference

**Mounted comparison.** The [first plan](SOURCE_PLAN.md) paid to advance selected doors and parked the deliveries. References of 9, 11 and 13 transfers gave early, joint and late returns as predicted. The unadjusted reference came late. The early arm preserved only 13 original transfers. Withdrawing the resident at 67 to stop later traffic reduced that to 11, contrary to our prediction of 32. The matched, late and unadjusted releases preserved all 32 with either setting at 67.

**Ordinary purchases.** The [second plan](ORDINARY_PLAN.md) gave one grant on separate copies to each of 146 previously active stations outside the source's 21 stations. On 71 copies the setup left all 21 untouched. All 71 reproduced the single flight, preserved the joint projection and returned late. The other 75 lost the full projection. Twenty of these still gave the same six initial entries at 12 as a clean late trial.

**One relocation.** Move one resident between distinct members of that panel and let ordinary service refill the vacancy. The apparatus supplies the relocation. Stop the destination's ordinary one-grant trace at the first visit to the vacancy. Until then every sender has the same balance and door as in that trace. If a protected station comes first, reject. If the trace stops elsewhere, the vacancy stays empty. This leaves 783 of 21,170 ordered moves with every balance restored and all 21 protected stations untouched. Advancing the doors on each retained prefix gives exactly one disjoint eleven-transfer return via 27, the move to 69 from 31.

The independent [native enumeration](audit_moves.py) actually performs every relocation, tests balances and protected pages, then releases one and two grants separately on each qualifying opening. Both service enumerations gave the same digest. The six entries at 12 gave 90 early, one joint, 688 late and four other words. Only the joint trial gave the target word. The first six entries give no guarantee of retaining the entire route.

## 1 · Why extra funding alone cannot set this return

Allow any finite sequence of ordinary grants with free settlement, no withdrawals, and no contact with the protected stations during setup. Test the reference which leaves 27 for 44, returns to 27 and first reaches 12 on transfer eleven via 27, independent of the source arm. This restriction matters.

Each of the following working stations issues on a single grant at the quiet opening. It therefore starts with one resident. It keeps that resident, and by settlement it must pay for every new entry. The first doors come from the single purchases. Later doors follow in cyclic order.

1. A second issue at 46 or 44 pays protected 27. A second at 31 pays 50. That forces at least the following cumulative payments, ending at protected 7.

       50 → 77 → 50 → 73 → 102 → 139 → 102 → 137 → 102 → 73 → 48 → 29 → 16 → 33 → 16 → 7

   Count each occurrence from the start of setup. For example, two entries at 50 force its first two issues even if one had already happened. No ordering of the whole chain in physical time is assumed.
2. Thus 31 and 46 may each pay at most once. Their first doors point to each other. A first external entry or grant would leave a surplus inside that pair, impossible at clearance. With no external entry neither can start. The first doors of 71 and 96 lead into that pair through 71. A second issue at 69 pays 96. This leaves zero or one prior issue at each of 44 and 69.
3. The ten transfers before the final payment to 12 must form a closed walk at 27. They stay within five contacts. The [checker](source_check.py) enumerates all four settings of 44 and 69 in this 46-station neighbourhood. It respects the fixed exits at 27, 31, 46, 71 and 96, and even permits arbitrary exits at all remaining stations. No walk qualifies.

The result excludes only this protected, disjoint reference set by grants alone. The relocation supplies a vacancy which breaks step 2.

## Replay

Run `python -IBS source_check.py` and `python -IBS source_time.py`. In the native environment run `python -IB` with each acquisition below, then with `audit_moves.py` for the full independent enumeration. The acquisitions compare both service orders and check against the archived pages.

| Acquisition | Record | SHA-256 |
|---|---|---|
| [Mounted](source_race.py) | [Books](source_race.json.gz) | `796e0a4563d38d524385d59238e1a5a7f155f936d4e44bf8b9f8c444050d93b9` |
| [Ordinary](ordinary_source.py) | [Books](ordinary_source.json.gz) | `97caea3356562f0530ef07bb5ff39be76323b2f6503244c970819e7742b1112d` |
| [Move](move.py) | [Books](move.json.gz) | `061dcd8d87d6f43fe3f807d28224cd3442d96e8e88d372ba24b3798800b3c451` |
