# Which clock readings can change the recoil comparison?

**2a and 2b · bounded Level 202 · OW-26.** In the [four releases](README.md), L can tell whether V made its first payment before or after receiving the donor's signal. On its first receipt L reads **2 or 3** from V's clock. A second instrument, calibrated from earlier records at M, predicts a difference of **12** in a sum of two reported counts. It works for callers 2 and 48 on both preparations.

There is a sharp limit to the cancellation of unknown local reactions. If a station can use all reports delivered through capture, **four reporters at V and five at L** can spoil the comparison. All the other reports can be retained. Even among these nine readings, only one linear combination per receiving station needs to be lost.

[Earlier signed books](books.json.gz) · [New native reports](impulse.json) · [All-peer reconstruction and acquisition](impulse.py)

## Who can know the donor's identity and the order?

Fix one [402/405 arm](../README.md) at a time. Admit a unit at 2 or 48. Admit another at V (…576131) either jointly or after clearance. V's first outlet goes to L (…576134), its second via M (…152164) to R (…152167). The [paired tickets](README.md#which-grant-enabled-which-payment) assign the donor to R on joint admission and to L on serial admission. Each of these four receivers adds exactly one receipt. Match payments and receipts by direction and ordinal.

| Registration and local receipt | Joint, either caller | Serial, either caller |
|---|---:|---:|
| L reads V on L's first | 2 | 3 |
| M reads V on M's third | 3 | 3 |
| R reads M on R's first | 3 | 3 |

Thus the issue to L precedes V's third receipt on one order and follows it on the other. This orders **V's issues**. It does not put L's receipt before V's third on a common clock. R also reads reporter 120 as 45 for caller 2 and 46 for caller 48 on both orders. R can distinguish callers, but the order leaves its readings invariant.

**A prediction using two other reporters.** Sum the latest reports of 25 and 101 on M's second receipt, before either release. This gives 207 on the paid arm and 189 on the blank. L should read that same sum on joint admission and twelve more on serial admission. M should read twelve more in both cases.

| Arm | M before | L joint | L serial | M after |
|---|---:|---:|---:|---:|
| Paid | 207 | 207 | 219 | 219 |
| Blank | 189 | 189 | 201 | 201 |

Both callers give the displayed readings. For instance, at L on paid serial admission the two reports are 131 and 88 from caller 2, or 130 and 89 from caller 48. The exchange of one count cancels. At V the sum for reporters 12 and 48 is 181 on paid and 169 on blank in every case.

The choices were made from the earlier signed books before registering the new pairs. Fifteen native registrations on two collar widths, both traversals, both arms and four releases each give 480 comparisons. All signed payments repeat. Each sum combines **separate registrations** of the same experiment. These are count statistics. A physical duration or energy would require its own calibration.

## A complete local test

Take joint minus serial for caller 2, less the same difference for caller 48. Allow each station a separate arbitrary function of its prior records, local grants at their actual positions, signed payments and selected latest peer reports. Add the results over stations. Consider all reporters allowed by the [two-monitor service](../../../../../../../../service.c), one even and one odd register in each native trial. The peer reading here is the latest reported receipt ordinal, `latestForeignCredit`. The theorem concerns this observable. Extra acknowledgement channels or newly installed source labels would require checking their records too.

The reader carries a separate column for every possible origin. A payer transmits the latest known value in each column. At a receipt take the componentwise maximum and set the receiving station's own column to its new receipt ordinal. The recurrence of each column is independent of all other columns. Induction along matched tickets therefore reproduces the individual registrations together. Unvisited origins have value zero. Of the 453 previously active registers, all are included, and new origins enter at their first receipt.

For fixed caller, only **V and L** have different records across orders, even with every compatible report. At V the grant and receipt order differs. At L the reported marks can differ. At each of these two registers take caller 2 minus caller 48 in the newly recorded vector. These are all nonzero entries, identical across arms.

| Receiver | Orders | Reporters, in order | Difference vector |
|---|---|---|---|
| V | Both | 12, 48, 102, 120 | +1, −1, −3, −1 |
| L | Serial only | 15, 25, 97, 99, 101 | +1, +1, −3, −2, −1 |

At L on joint admission the vector difference is zero. Earlier reports agree within each arm.

**Sharp condition.** Retain the compact records and let a station read any fixed linear measurements of its new reports, with arbitrary subsequent processing. All such local reactions cancel precisely when every measurement at V and L annihilates its displayed difference vector.

* Sufficiency follows by cancelling the two orders everywhere else, then cancelling the two callers separately for each order at V and L.
* If a measurement at V separates the callers, the grant position identifies the order. A local indicator can select one cell. At L the joint readings already agree, so distinguishing the two serial readings suffices. Either failure gives a nonzero contrast.

Thus a maximal linear choice at each location keeps every direction perpendicular to its one difference vector. For selecting individual raw reports, deleting just the four and five displayed entries is necessary and sufficient. An alternative keeps **every reporter's order history**, recording whether the report advances or repeats relative to the same reporter's previous reading, starting at zero. Every distinguishing entry advances for both callers. All other entries are already safe. Comparing numeric values across reporters is a different instrument.

## When must a price be fixed?

An impulse determined at each receiving station from its record immediately **before** the new receipt can use every earlier report and the identity and slot of that payment. At V and L this excludes the only new reports that could spoil cancellation. The same result permits all reports elsewhere. Freezing at V's first issue is too late on the serial arm. V can already distinguish the caller. A response of V's grant electronics after that receipt needs the same check.

This is a result for additive reactions at single stations. The [fourteen-contact result](README.md#a-conditional-price-comparison) uses a different information set. With the new reports, a joint function at V and M could combine V's grant order with M's exact 25 reading across one bond.

A quantitative alternative is to bound the sensitivity to these reports by independent measurements. If the response changes by at most $K_V$ or $K_L$ per unit of absolute report difference at fixed compact history, the residual magnitude is at most $12K_V+8K_L$. The two V differences have absolute sums six each and the L serial difference has sum eight. Opposite linear slopes for the two V orders and the appropriate sign at L attain the bound. It can enter the [conditional inertia bound](README.md#a-conditional-price-comparison). No clock registration establishes those sensitivities, guide recoil or a common proper velocity by itself.

Run `python3 -IBS impulse.py` here to reconstruct all columns, or `python3 -IB impulse.py --acquire` in the reference environment to repeat the 15 native registrations. In the archive each observer–reporter pair lists 2 joint, 2 serial, 48 joint, 48 serial in that order.
