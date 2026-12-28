# A paid probe distinguishes the two short routes

On a complete Level 4 sphere, observer 4141 received a paid task on its first credit after the returning flight B. It received nothing after the three different-door bends of A. The same detector also paid after a third flight C that crossed the measured station through a different door. These trials establish which local passage the meter senses. [Registered predictions](PLAN.md) · [Native books](books.json.gz) · [Readings checked from both sides](readings.json)

## 2a · Calibrating the later task

All trials start from the same opening. Observer 4159 starts empty. A first paid delivery fills it. On B the primer comes from 4154. On A and C it comes from 4156. One subsequent grant starts the science flight. In each case 4147 receives the same ticket from 4156 at its first credit. On a separate copy, one more grant there pays 4684. The local calibration instead places the science grant directly at 4159. The blank omits this grant. No label is present on the measured path.

After clearance, give 4159 one probe grant, then give 4152 one challenge grant. If 4152 already received the probe, it can pay the challenge to 4141. A second version puts the probe grant at the shared last payer 4156. The columns show the actual probe paths and final task on both intake priorities.

| Preparation | Science path | Probe from 4159 ends at | Probe from 4156 ends at | Task at 4141 |
|---|---|---:|---:|---:|
| Blank | None | 4147 | 4147 | 0 |
| Local calibration | 4159 → 4156 → 4147 | 4152 | 4152 | 1 |
| A | 4129 → 4134 → 4133 → 4156 → 4147 | 4674 | 4674 | 0 |
| B | 4156 → 4159 → 4156 → 4147 | 4152 | 4152 | 1 |
| C | 4154 → 4159 → 4156 → 4147 | 4152 | 4152 | 1 |

The local and blank standards predict all six held probe outcomes. At 4159 one earlier outgoing payment advances the ready side from 4156 to 4152. The more distant probe from 4156 distinguishes A from B/C through the prepared doors at 4133 and 4159. A zero challenge at 4152 never pays 4141. These are deterministic outcomes on these prepared routes.

## 2b · Which information survived?

B and C receive one grant at 4154 and one at 4156, in opposite orders. Their two exposures together make the same four directed payments. Only the order of the two receipts at 4159 differs in the cumulative compact notebooks. They arrive on credits 1 and 2. On B the payers are 4154 then 4156, and on C they are 4156 then 4154. On both arms 4159 then pays 4156 at its own credit 2.

After the second clearance the holdings, ready sides, paid counts, source masks, pages, clocks, current scheduler position and other native transition inputs agree over the entire bank. The acquisition checks every field of the native view except the append-only tape, then compares every used notebook. All funding at local notebook versions also agrees. The [native service](../../../../../service.c) appends each local entry and never reads earlier tape to choose a later issue. Consequently, on these unmarked histories, any common future grants and service choices produce identical new native readings by induction. This applies to choices based on those new readings and independent randomness coupled identically. A scientist with access to 4159's earlier entries can recover the distinction. Reading the first payer there and choosing where to spend one grant actually paid 4141 on B alone. This comparison uses memory and a declared feedback rule. [Acquisition](acquire.py) · [Bilateral reader](read.py)

For matched incident photons scattering elastically on identified resting targets in a common frame, the two science flights B and C have the same last deflection. At 4159 B returns through its entrance and C crosses through a different door. The proposed icosahedral bearings therefore give B an extra inverse-energy shift of \((1-1/\sqrt5)/m\). Coplanar 120° bearings give B an extra \(3/(2m)\). Both assign more softening to B. A common detector that is strictly sensitive on the enrolled interval could test this comparison without an energy unit. The proposed incident sources differ, and the accepted photon population, physical scattering and detector response are still open. A prospective reading of the unmarked bank after this clearance cannot supply the required strict contrast. A witness present during the collision or an instrument with a different physically calibrated record remains available to test. [Recoil theorem](../../../README.md) · [Two angle predictions](../../../GATEWAYS.md)

An additional experiment sends marked originals to a second receiver. Its task ordering reverses when two labels exchange, and a third control erases the original author's identity in transit. [Carrying the order of the turn](marked/README.md)

Run `python3 -IBS read.py` for the independent reader and `python3 -IB acquire.py` with the candidate's native dependencies to reproduce the books.
