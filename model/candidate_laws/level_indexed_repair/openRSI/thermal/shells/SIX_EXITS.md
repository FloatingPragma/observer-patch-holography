# Count repeated inputs without knowing their locations

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1477.** Over six repetitions, one input at 1350 per repetition produces **470** receipts in one experiment and **452** in another. Moving it to 1852 gives **233** and **215**. Pool both inputs and the totals are **382** and **346**. The difference is exactly **18 per input**, even when none of the totals add. This measures a count of repeated admissions from two pooled readings. It requires no price for a terminal contact and no assumption of equal response at equal radius.

[Plan](CARRIED_PLAN.md) · [Native acquisition](acquire_carried_exits.py) · [Signed receipts](carried_exits.json.gz) · [Replay](carried_exits.py) · [Why two shifts failed](EXIT_WORK.md)

## What the observers compare

Each station counts receipts on its own clock. A payment gives one issue at its sender and one receipt at its recipient. The sum counts work across observers. It gives no common elapsed time. Use the next doors after [low](WORK_LOAD.md), before top-up. The laboratory mounts a fresh copy for each single launch, with one unit at every worker except one vacant layer immediately outside a disk. A single extra unit inside moves until its first payment to the layer. Count that last receipt too.

Use radius 14 in the [unit contact chart](contact_chart.py). The apparatus has 481 working positions inside. It can be centred at 1338 or any of its six second neighbours. Identify interior positions by translation and match the three doors by cyclic rotation, treating any exit as a stop. The replay checks the correspondence on every station. Carry only the resulting next doors to the next apparatus. The laboratory supplies the registrations, resetting of vacancies, repeatability, clearance and comparison of the books.

Repeat a fixed list of launches three times at the central setting. From that same calibration compare six further repetitions centrally against one repetition per shifted centre. The launch sites **stay fixed**. The counts exclude the three common repetitions. Reverse the six shifts for a second test. In the control use 1338 in place of the last shift to 1580.

| Repeated inputs | Central | Shifted, either order | Control | Difference / 18 | Separate count at 1993 |
|---|---:|---:|---:|---:|---:|
| 1739 | 836 | 818 | 814 | 1 | — |
| 1574 | 1,281 | 1,263 | 1,281 | 1 | — |
| Empty | 0 | 0 | 0 | 0 | 0 |
| 1350 | 470 | 452 | 456 | 1 | 1 |
| 1852 | 233 | 215 | 212 | 1 | 1 |
| Both | 382 | 346 | 308 | 2 | 2 |

The last column uses [the ten-grant survey](JOB_COUNT.md) on separate purchase copies. Its private purchases informed which inputs the laboratory repeats. This is agreement on amount under that preparation. A stored job has yet to generate the repetitions by itself. Equal readings for 1739 and 1574 give no evidence of sensitivity to their location. The control on 1574 would even report zero.

## Why the subtraction is exact

Pull each aperture back to the central contacts. Give the six shifted centres one launch each at fixed s. In the central labels this puts one unit at each of the six second neighbours of s. The check verifies this for each source. All first and second neighbours here lie inside.

1. Work in units of surplus above the retained one. The sequence of single launches with renewed vacancies is equivalent, for issue counts, to a disk with absorbing exits and all the grants present at the start. Earlier legal issues remain legal under added funding. Each complete clearing has the same counts by the [first excess issue argument](THIRD_GRANT.md#why-three-is-the-minimum-here). A finite surplus clears since infinite issues would propagate to an exit.
2. Start with **nine** at s. Send all nine, three per neighbour. Let each of the three neighbours send three. This spends 18 payments and leaves three at s plus one at each second neighbour. Every next door has returned to its initial position. All 18 receipts were internal. This is a legal order for the counting argument. It need not be the order of the observed books.
3. The resulting surplus is exactly the three common launches and the six shifted ones. Repeating the local argument for each source works even when their neighbourhoods overlap. Clear the rest in either order. The counts on the common prefix cancel. For N inputs per repetition, the difference is $18N$. The registered final doors coincide too.

This also works with another aperture shape that admits the translations and the same interior turns. The proof uses only the payment rule, local support and the measured registration. The decoder of N gets just the two totals.

## Two tests that led to the protocol

[Prior forecast](SIX_PLAN.md) · [Native acquisition](acquire_exit_work.py) · [New books](six_exits.json.gz) · [First three centres](exit_work.json.gz) · [Replay](six_exits.py)

**Keep the disk fixed and move the launches.** At radius 15 with 547 workers, compare nine central-arm launches at s with three there and one at each of its second neighbours. This earlier comparison includes the common three. Move the last of the six back to s for the control.

| s | Nine at s | Spread, either order | Control |
|---|---:|---:|---:|
| 1739 | 2,358 | 2,340 | 2,342 |
| 1574 | 2,645 | 2,627 | 2,633 |
| 1350 | 1,186 | 1,168 | 1,234 |
| 1852 | 719 | 701 | 750 |

Check every local receipt count. The excess is three at s, three at each first neighbour and one at each second neighbour. Every rim observer receives the same count in both arms.

**Start each disk separately.** Return to radius 13, with 256 trials per included launch per disk. Start each centre with its own low doors. Take the central mean minus the mean of the six shifted means. Count zero if a disk excludes the launch. The table compares this finite result with the [limiting work](EXIT_WORK.md#two-different-ways-to-value-the-last-payment).

| Launch | After 256 | Limit |
|---|---:|---:|
| 1739 | +3.449 | +3 |
| 1574 | +3.546 | +3 |
| 1350 | −2.479 | −2.15824 |
| 1852 | −2.999 | −2.15824 |

For the interior starts the unit drift equation applied twice gives $T(s)=2+T(s)/3+\sum_{w\in R_2(s)}T(w)/9$. This proves the difference of three. For the other two starts one first neighbour already lies outside. The second equation there is invalid and two shifts exclude the launch. The sign reversal is a failure of coverage. The radius 14 test restores coverage and removes the finite remainder.

## What this gives a gravity experiment

The six shifted differences average to three receipts per repeated unit. This recovers the **even** numerator for one fully enclosed unit in the [displaced comparison](TRACE_MOMENT.md) without installing its quadratic weight. The [price theorem](FOURTH_PRICE.md) specifies which conserved accounts value different jobs equally. The experiment supplies neither that value in inertial units nor a measured area variation. A fixed count of imposed launches could give the same result in the absence of gravity. For a further test, withhold the repeated inputs, prepare the two jobs privately and seek an independent response of the same observers to what remains after clearance. Their [joint entropies](JOINT_DISKS.md) already fail one proposed response. A [geometric implication](../../../experiments/tidal_shape/DISPLACED.md#strength-from-the-monopole) still needs proper surveys, energy, entropy and area calibration or independent equivalents. No fall, clock shift or light deflection is inferred from these counts alone.

Run `python3 -IBS six_exits.py` and `python3 -IBS carried_exits.py` here. Native repeats use `python3 -IB acquire_exit_work.py --six` and `python3 -IB acquire_carried_exits.py` with the law dependencies. Both acquisitions checked both priorities and both traversals.
