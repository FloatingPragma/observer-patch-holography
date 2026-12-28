# A reversed transverse input redirects a moving shortage

The [tracked shortage](../motion/README.md) reached station 1121 through the same incoming contact under three independently readable transverse preparations. Reversing which lateral station had paid earlier changed which neighbor subsequently counted one fewer receipt. The fork's initial hand stayed fixed. Its ordinary cyclic payment rule predicted every ordered outgoing list in the crossed trials.

## 2a · Follow the same incident shortage through a controlled fork

On the bounded Level 202 ball around 1228, placement 1, seed 1477, withhold one payment initially at 824 and compensate at distant 164. The no-beam comparison leaves 824 fully funded and compensates the transverse blank at 164. All nine source and control settings have 506 surplus units. Each active transverse preparation withholds a single unit at one lateral payer. The emitters' first two or three positive issues fix which one paid 1121. Its first intake confirms this independently, before its later beam measurement. All ready doors are fixed across the nine settings. [Preparation](PLAN.md) · [Matched books](books.json.gz)

With the 824 unit withheld, the intake is shorter by one at successive stations 919, 1016 and 1121, each on the contact from its predecessor. At 1121 the following difference is read against the no-beam blank for the *same* transverse preparation. The parties match every payment at both ends. The last column is 1121's cumulative receipt count at the first issue of the measured payout, with and without the beam.

| Earlier transverse input | Second payout with moving shortage | Second payout in its blank | Neighbor losing a receipt | Fork clock, beam / blank |
|---|---|---|---:|---:|
| Both lateral stations paid | 1018, 1016 | 1018, 1016, 1228 | 1228 | 5 / 6 |
| 1018 paid, 1228 missed | 1228, 1018 | 1228, 1018, 1016 | 1016 | 4 / 5 |
| 1228 paid, 1018 missed | 1228 | 1228, 1018 | 1018 | 3 / 4 |

The fork's earlier two recipients are identical in the two active preparations. The fork pays 1018 and 1016, turning its next side to 1228. The settings separate at the following intake. In the no-beam control, a return from 1228 occurs only when that station missed its first payment to 1121. The two active no-beam intakes thus have widths three and two. Removing the separately observed incoming 1016 payment removes the last outgoing ticket from each list. A forecast using the lateral-only fork calibration, the off-field upstream beam reading and the fixed three-door cycle gives every recipient in all 18 cases, including both priorities. Its inputs omit the held crossed fork's intake. The downstream receivers confirm the lost receipt on precisely the forecast contact. [Counts, clocks and crossed predictions](readings.json)

The first plan also supplied a fourth surplus unit to a saturated emitter. Neither lateral source could make a fourth first-visit payment. The fork received the same early input on all three settings. An extra fourth unit at the beam source likewise failed to produce a positive early incident beam on either enrolled choice of upstream ready doors. Native service pays at most three times at one visit and at most once through each side. The 36 control histories cover both receiver priorities. This bounds the reading on the enrolled early visits. [Control readings](capped-readings.json) · [Control books](capped-books.json.gz)

An actual incoming preparation changes the trajectory of a measured deficit. The comparison uses a named lateral contact and an ordinary return payment as its calibrated input. A field strength, metric angle of deflection, and charge in an independent electric-field calibration remain open. The three outcomes are explained by the native payment counts and door memory.

Run `python3 -I -B experiment.py` to reproduce the first table and `python3 -I -B experiment.py --capped` for the surplus control. Add `--acquire` to regenerate all corresponding native journals and compare their bytes. [Checker](experiment.py)

## One common reference and a reversal at both moving branches

The second experiment enrolls *both* earlier paths. In A the initial deficit starts at 824 and passes 1121. In B it starts at 1012 and passes 1339. Every physical arm collects 504 surplus units. Their common comparison B − A reads +1 through the 1121 path and −1 through the 1339 path, including the last incoming contact to each fork. The two forks have 1228 as their common inner neighbor. Their outer neighbors are 1018 and 1456. The inner preparation withholds two units at 1228 and the outer preparation withholds one at each outer neighbor. In either case exactly one lateral neighbor pays each fork on its first intake. The actual payer switches at *both* forks before the beam arrives. The opening ready doors are identical across all nine preparations. [Paired plan](PAIRED_PLAN.md)

| Earlier lateral donors at both forks | Recipient recording +1 from 1121 | Recipient recording −1 from 1339 | Local clock at 1121, A / B | Local clock at 1339, A / B |
|---|---:|---:|---:|---:|
| Both | 1228 | 1228 | 5 / 6 | 6 / 5 |
| Outer only | 1016 | 1224 | 4 / 5 | 4 / 3 |
| Inner only | 1018 | 1224 | 3 / 4 | 4 / 3 |

Each named recipient's next intake confirms the signed change on the stated contact. In the blank, 1228 records both changes on different incoming contacts and its total difference is zero. Across the active reversal the +1 reading changes destination and the −1 reading stays at 1224. A concrete asymmetry is visible at 1228. After its first intake, its only payout went to 1121 in the outer-donor setting and to 1343 in the inner-donor setting. Neither went to 1339. The baseline fork cycle and beam-only input difference predict all 36 ordered fork payouts across both receiver priorities. This comparison shows that opposite *relative* one-unit readings need not bend oppositely when observers reverse the lateral input. Both arms carry the same kind of initial funding deficit. [Paired readings, downstream tickets and clocks](paired.json) · [Local books](paired-books.json.gz)

Run `python3 -I -B paired.py --acquire` for fresh acquisition and comparison with the preserved prefixes. Each acquisition also continues to clearance. The finite prefix boundary selects records for archiving. The clocks in the table count each fork's own receipts. [Paired checker](paired.py)
