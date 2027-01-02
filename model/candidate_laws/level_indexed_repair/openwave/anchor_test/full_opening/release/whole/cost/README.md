# What does W’s six-date response cost?

**2a and 2b · OW-03 · Whole Level 0 opening 5007.** W can buy the same three payments for **two grants in all 384 trials**. Two preparations give W and both its neighbours identical records at the intervention. W then hears a different answer. A price measured five links away distinguishes those preparations.

[Native books](books.json.gz) · [Purchases and releases](acquire.py) · [Independent reader](read.py) · [The twelve matching free books](../README.md)

## Buy the work on a copy

After the opening clears, give one unit to 25 and then one to the selected bidder, clearing after each. Release 96 units each at 0 and 1 together. Repeat with 102 each and both intake priorities. Worker 35 (W) counts new receipts. Each of receipts 25 through 30 gives a separate test date. No service duration enters.

* **Price.** Stop a copy at the end of that intake. With others waiting, W makes three payments, one through each door. Give one grant only on refusal and retry. W pays once unaided and needs two grants. It regains the same next door and cannot pay again. On an untouched copy before release, each worker has just its resident.
* **Response.** On another copy give W three units at the same stop and resume ordinary service. Write 1 if the **second new receipt** shares an intake with another receipt before W’s next issue, otherwise 0. Six bits compare six experiments. They do not show six oscillations in one release.

On the twelve bids the price at W is constant. Two different purchases **before release** distinguish the four responses. On separate cleared copies with everyone else waiting, ask 2 to pay until 13 receives once and 6 to pay until 21 receives once. Each payment needs one grant. Earlier outgoing payments are part of the bill.

| Grants at 2 | Grants at 6 | Bids | Response at dates 25–30 |
|---:|---:|---|---|
| 2 | 2 | 3, 6 | 001000 |
| 2 | 3 | 10 | 011000 |
| 1 | 2 | 23 | 001010 |
| 1 | 3 | Other eight | 111001 |

The table covers all 48 repeats across bids, sizes and priorities. It was selected retrospectively. These bills measure how many dispatches reach a specified door.

## Count issues separately from grants

Ask 28 to pay W once with others waiting. The cost $c$ is one except on the last row, where it is two. Let 15 respond instead. On the costly branch, 28 pays 15, which pays back, then 28 pays W. One grant now suffices on either branch.

This detour also appears in independent single-grant runs to clearance. Starting at 28 takes exactly $2c$ more issues than starting at 22. The route adds 28 → W → 22 and, when $c=2$, the two payments through 15. Each run collects one unit.

Give W three single grants with clearance between them. The third path runs W → 28 → W → 22 → W → collection, with the same optional detour. For every worker, adding its issue counts on the three paths to its free release count gives its actual total with the three-unit intervention at **any** tested date. The issue totals can stay fixed while the response changes.

## Change one distant next door

Replace the setup by the first two rows below. Only 30 and 37 have different setup records. After clearance only worker 30 has a different next door. The shortest working path from W to 30 has five links. W's entire free book, the three nearby purchases and all five single-grant paths above agree across these two setups.

| Setup in order | Grants for 30 to reach 29 once | Response |
|---|---:|---|
| 30, 37 | 2 | 001010 |
| 37, 37 | 3 | 001000 |
| 30, 37, 37 | 2 | 111001 |
| 37, 37, 30 | 2 | 111001 |

At receipt 29 on the first two setups, W, 22 and 28 have identical book prefixes between setups. Every worker within two links has the same spendable amount and next door as its counterpart. Both releases with three extra units produce 6,756 issues at size 96. Yet W's receipt 31 is grouped only in the first. The last two rows equalize the setup grants by site. All measured continuations then agree. They also show that the bill at 30 alone cannot predict the response generally.

Any test confined to W and its two neighbours, with the outside held and the same choices based on their records, gives identical results from those matched cuts. Each allowed grant or request starts with identical local data and preserves the match until an outside input. The distinction therefore tests the surrounding preparation. The local price gives no independent rest energy or calibration in seconds.

The control was selected by exploring pairs of setup grants with an independent service replay. Run `python3 -IBS read.py` here. With native dependencies, `python3 -IB acquire.py` checks both traversal orders and the archive. The counts include repeated designs.
