# Same occupied jobs, different returns

**2a and 2b · OW-26 and OW-27.** Observer 732 sends a payment to 653. Once 736 has received it along the chain, which receipt at 732 comes next? After the supporting grants the answer depends on *how* the extra job was filled, even when the entire list of filled jobs agrees. A response to that list alone fails on the [registered comparison](LOAD_ECHO_PLAN.md).

## Two measurements on separate copies

Use [low](WORK_LOAD.md) in the bounded Level 202 opening, seed 1477, placement zero. Of the 265 seats initially vacant, 186 now pay on demand. Prepare one extra unit via 1852, directly at 720, or neither. Cross each with a further unit at 1350 or none. Compare at three stages.

* Without support, launch immediately after the private grants clear.
* Supply three units on the [four programs](JOB_COUNT.md). Give one each at 2136, 2136 and 3647 with clearance between them, put 3647 first and the pair together, give all three together, or use two at 1854 together then one at 3647.
* On separate copies also give one each at 1354 and 720 together.

Launch one unit at 649. Give nothing more. Match each issue to its receipt by contact and ordinal. There is only one active unit. Record the first visit to 732, its dispatch to 653, the first subsequent visit to 736 and the first return to 732 **after** the visit to 736. Count receipts on 732's own book after dispatch through that return. The position columns count transfers from 649 along the shared chain. They carry no duration.

| Preparation | 732, 736, return positions | 732 receipts | Last payer | Transfers through clearance |
|---|---|---:|---:|---:|
| No support, any addition | 1, 27, 31 | 3 | 821 | 95 |
| Three or five grants, no addition via 1852 | 1, 27, 31 | 3 | 821 | 95 |
| Three or five grants, via 1852 | 1, 3, 9 | 1 | 653 | 29 |

The 1350 choice leaves these answers unchanged. The [native records](load_echo.json.gz) agree across both traversals. Each intake priority gives 54 pulses and 108 separate assays. For each assay restore the preparation just before or just after the pulse. Give one to every seat and check the immediate issues and matching receipts on the first paying lane. This intervention tests the occupied set and the next payee. It never funds the pulse.

## What moves the reading?

Compare 1852 with direct funding at 720 for each program, stage with support and 1350 choice. All **16 pairs per priority** have identical occupied sets before and after the pulse. Relative to omitting this addition the extra job pays 807 from 720 after three grants and 809 from 900 after five. The pulse touches none of the seats vacant after low except 122 where it stops. Yet the pre-launch assays distinguish the next payee at **20** occupied seats after three grants and **21** after five.

At 653 the extra preparation receipt changes the next payee from 732 to 736. Observer 732 has three more preparatory receipts on that arm. Its credit modulo three agrees and its first three pulse postings agree on both arms, receive from 649, pay 653, receive from 653. If that information fixes a common positive duration to the next receipt, the three-receipt interval is strictly longer. Older entries can distinguish the arms. [A second experiment](CROSSING_RETURN.md) holds the whole local book fixed.

Thus preparation changes both the incoming contact and where the reply falls on the observer's clock. An occupied seat alone supplies neither an inertial mass nor an optical cause for this change. See the [independent price bounds](PRICE_BOUNDS.md) and [work counted at the rim](RIM_JOBS.md).

Run `python3 -IBS load_echo.py` here for the [replay](load_echo.py). With the law dependencies, `python3 -IB acquire_load_echo.py` repeats the [acquisition](acquire_load_echo.py) and compares the uncompressed archive.
