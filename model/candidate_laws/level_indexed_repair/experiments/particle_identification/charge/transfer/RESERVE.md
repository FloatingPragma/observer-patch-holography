# Reading one extra unit by limiting the return

**Two disjoint groups recover the shortage and the reserve in all 3,168 shifts.** One uses at most eight entries per signed station, the other at most ten per relay. This includes all six cases where the [ordinary surroundings](PAIRED_STOCK.md) hid the reserve. The reading is an extra payable unit on a supplied instrument. Its equivalence to a rest energy remains open.

The test uses **level-indexed repair v0.1** on the Level 202 chart. The final law remains open. [Plan](JUNCTION_PLAN.md#an-instrument-to-bring-the-reserve-into-use) · [Native experiment](reserve_run.py) · [Independent groups](reserve.py)

## 2a · Leave room for one more payment

Start every working station at four, apart from the instrument below. Allow a blank or shift one unit between any two of the 33 eligible stations. These are the nonzero stock coefficients with three working neighbours. The shift changes one opening to three and another to five. Keep their starting directions unchanged. Group A reads only the 33 stations. Group B reads only the 49 neighbouring relays. Supply the contact lists, the detector setting and access to each group's reports. Withhold the seed, shift, grant lists and any service dates.

1. For each eligible centre choose a neighbouring relay V that faces, in cyclic order, another signed station, an outside station W and the centre. The geometry allows a different V for every centre. Start these 33 relays empty and ready to pay in that order. The other 16 relays keep four units.
2. There are 26 distinct W stations. Each guards one or two chosen relays. Place those relays among its first two doors. This completes the instrument. All three contacts at each relay and W work.
3. Start ordinary service with the even stations. Every centre except the donor pays all three doors. The donor pays two. Its unused door gives a missing contact. A finds it among issues before the first receipt. B finds the very same gap among receipts before the first issue.

Each empty V receives three or two, so it pays the other signed station and sometimes W. It never pays its assigned centre on this first return. Unselected relays pay everybody. Each eligible centre therefore gets exactly **two returns**. An ordinary centre or a donor has one resident before these returns. The station with the reserve has two. On the next visit the former pay twice and the latter three times.

**A's test.** At the reserve station three initial issues, two receipts and three further issues put its spending four above its receipts by entry eight. No other centre can attain four. No timing information is needed.

**B's test.** Each selected V pays once or twice after its first intake, exactly the number of receipts less one. W received at least two returns since only one payment was missing and at most one chosen relay can consequently skip W. It pays V on its next visit. This gives V a positive second intake. Each unselected relay has work left after its first three issues, so an immediate fourth issue shows an empty second intake. Read up to the first issue after this second opportunity. That takes at most ten entries. Count the payers in the second intake across all relays. The only eligible payer appearing three times is the one with the reserve.

This proof permits arbitrary initial directions at the signed stations. The detector changes the opening at other stations. It needs no new memory in the repair law.

## 1 · Why 33 empty relays

Consider fixed instruments that can set relay holdings and directions but preserve four units elsewhere before the shift. Require every eligible recipient to spend four beyond its receipts by its second visit. Choose a donor away from the three neighbours of that recipient. Each of those relays receives three payments. With a resident it pays all three doors. Empty, it misses just one. A recipient getting all three returns can spend only three beyond its receipts. Thus each eligible recipient needs its own missing return on full input. At least 33 empty relays are necessary in this class. The construction attains the bound. Identifying the last address by elimination or waiting longer would change the requirement.

## 2b · Predictions and controls

For each of three starting direction lists, seeds 83601, 83602 and 83603, test all 1,056 ordered shifts and a blank. Both groups recover both ends on every shift. A change of sign modulo three is unnecessary. There are 1,548 shifts with zero change and 810 of each nonzero sign. Neither group finds anything on the three blanks. Removing the instrument hides the extra unit on all seven tested shifts per seed through the same five half-services. With the same donor and different recipients the tested pairs produce identical books there.

### What an outside station will receive

On two more starting direction lists, seeds 83604 and 83605, predict a third group's records. Keep the 19 outside stations W with exactly one chosen neighbour V and with no collecting door at any neighbour. Each test includes a blank and 33 shifts, one per recipient. The donor is 32670726 except for the shift to that station, when it is 32674318.

Use A's first issues, including those from the three signed stations with a collecting door, and the report of which centre spent four beyond its receipts. The latter three stations each pay both working doors or a working door and a collector on their second opportunity. Their two working neighbours have both returned a unit. Thus for every signed station the first issues tell where the next two issues go. Add a third for the reserve.

Predict whether V appears at W's first and second intakes.

* If V missed the donor's first payment, it paid only its other signed neighbour. It is now ready to pay W and receives at least one unit from W. Predict absence then presence.
* Otherwise V paid that neighbour and W. It is now ready to pay the centre, then the neighbour, then W. W itself returns one. Predict a second payment to W exactly when both signed sites pay V again.

W can identify the two intakes by its own intervening issues. Both other neighbours always pay W twice. Each receives three payments at first unless affected by the one shortage. In that case V got its full intake, so W pays every door again and makes up any shortfall at the affected neighbour. No group needs a common measurement of elapsed time.

All **1,292 pairs of readings** match. Of these, 593 include V twice, 635 only at first and 64 only at second. Just **13** predictions change if the reader drops the reserve's extra issue. For 12 of these the archive also has 31 alternatives with the same donor and another recipient. All 31 lose the second receipt. The thirteenth has a different donor without a matched comparison.

For example, with donor 32670726, W = **33360998** sees relay 33360993 twice for recipient **33360944** and only once in the two intakes for each other tested recipient. This works on both new openings. It predicts one outward response to the reserve. It does not say which individual unit funded it.

## Reproduce

Run `python3 -IBS reserve.py` here. With NumPy and a C compiler, `python3 -IB reserve_run.py` and `python3 -IB reserve_run.py --outside` repeat the two acquisitions. Both use the [locality check](paired_window.py) with radii 21 and 26 and opposite traversal orders. The retained addresses are at most 15 contacts from the centre. The first five half-services agree and both regions continue to clearance. The local argument applies from Levels 12 through 202 with matching openings. The collectors, working contacts and exemption checks are those of the same chart. No full Level 202 simulation is claimed.

| Uncompressed archive | SHA-256 |
|---|---|
| [Return comparison](reserve.json.gz) | `5f2c7b55ebafce474653845a903fe34930500b7499a41098bb8ca581017669cb` |
| [Exterior test](reserve_outside.json.gz) | `8d4bdcb8f77109d7956365d042def945ddfff32b4a2b74cdf43d694f93b8233f` |

The repeated tests share hardware and starting directions. The shortage and reserve belong to the preparation. This comparison measures a local capacity difference. It gives no evidence yet for a stable species, electric charge, spin, proper duration or rest mass.
