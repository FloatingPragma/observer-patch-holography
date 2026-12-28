# Three ways for two units to arrive

Station 2 can receive a unit apiece from any two of its three neighbours. In every case it sends the same complete two packets. The two payees can nevertheless identify which neighbours supplied the units by comparing the entries in their own books. [Experiment records](records.json) · [Collider replay data](replay.json) [Play the observer records in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=field-capacity)

## Two independent payees identify the incoming pair

Settle whole Level 0 with stock four, placement 1 and seed 1777. Station 2 is the first cleared station whose three working neighbours all have their next paid doors facing it. Prepare all eight subsets of those neighbours by opening one grant at each selected source. Give nothing to station 2. Its bank is cleared at credit 94, entry 191. For each pair it records two receipts on credits 95 and 96 before paying either unit. No ordering between the sources’ clocks is assumed. [Selection, controls and stopping rule](PLAN.md)

| Donors | 1 receives at entry | 7 receives at entry | 2 sends on its credit 96 |
|---|---:|---:|---|
| 1 and 7 | 199 | 183 | Door 2, ordinal 33 to 1, then door 0, ordinal 33 to 7 |
| 1 and 13 | 199 | 182 | Same |
| 7 and 13 | 198 | 183 | Same |

All three pairs produce the same two issued tickets at 2’s entries 194 and 195, the same five-bit masks, all ten original page fields and the same clock reports (99, 98). Station 1 receives on credit 98 in all three arms. Station 7 receives on credit 90. Each payee's entry advances by an extra debit if it sent a unit. Given two incoming units, the two payees can recover their origins without the grant logs. The gate’s record independently confirms both incoming doors. With all three sources funded, the first two payees have the same receipt entries as in the 1-and-7 arm. The gate identifies the extra arrival on its credit 97.

On a second opening, seed 1901, the same selection rule picks station 28. Its two payees, 15 and 35, again distinguish all three pairs. This time the emitted clock reports distinguish one input pair as well. They read (98, 97) when 15 and 35 supplied the units and (99, 97) when 31 participated. [Rerunnable comparison of both openings](check.py)

## What occupation and exclusion mean here

Each gate distinguishes three one-unit and three two-unit incident patterns. Three units from distinct doors can all be present at one local stop before the first payment. The empty arm remains silent through clearance. Across twelve further runs with two or three units given to just one neighbour, the gate initially receives only one before paying. Eleven of those runs later deliver another unit through the same door. A local debit always intervenes.

For any passive gate cleared to its resident unit, ordinary service admits at most one new payment per door on its receiving visit. On its next outgoing visit it pays the full balance whenever that balance is at most three. Induction from clearance bounds the surplus by three and requires an intervening debit between receipts through the same door. This finite bound has a classical account in the service rule. The three arrivals advance the recipient’s own clock separately.

If three sharply distinguishable two-unit inputs are represented by orthogonal states and a reversible map assigns each the same complete pure outgoing state, its residual states must be mutually orthogonal. Their dimension is then at least three. The gate’s notebook and the payees’ records already retain the distinction. Unobserved travelling degrees of freedom could also carry it. If each unit is interpreted as an identical fermion, the three-unit holding requires at least three one-particle modes. The three incident directions supply candidates. Multiple bosonic modes fit the same occupation readings.

**OpenWave scope.** OW-04 and OW-07 use these readings as prerequisites for tracking multiple excitations and comparing their joint histories. Their intervening holdings and tickets are measured. Individual identity through a mixed holding, species, quantum statistics and the sign of an exchange remain open. [Independent direct and exchanged flights](../exchanged_pair/README.md)

Use `python3 -I -B check.py` to verify all 28 runs with the native candidate, then `python3 -I -B cards.py` to verify the replay.
