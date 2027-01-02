# Which route first confirms the return?

**2b · OW-27 · bounded Level 202 opening 1486.** Observer 19 can receive a fresh reply along a chain that bypasses 10. Sometimes both branches explain the very same first confirmation.

Count receipts after clearance. From 19[i] follow the first onward issues via 8, 21, 38, 23 to 40[j], then reverse that path to 19[k]. Compare the branch through 8, 3, 10, 23 from the **same** starts i and j. Match issues by directed ordinal. These exhaust the simple routes in the eight signed books. A walk revisiting a station can wait there instead, and taking earlier eligible issues cannot give a later first arrival. A tie places both chains in the receipt's past. It leaves attribution open.

For command 1, buy equal amounts at the named donors, with 40, 60, 80, 1820 or 3120 units each. Both priorities give these results in the [short](WARNING.md) and [long](BOTH.md) histories. At j and k the opposite marks first reach **exactly** i and j respectively.

| Donors | Via 21 and 38, i → j → k | Via 3 and 10, outward and return arrivals | Duration at 19 |
|---|---|---|---|
| 21 and 10 | 2 → 4 → 6 | 4, 7 | 3y + x |
| 21 and 38 | 2 → 4 → 5 | 6, 6 | 2y + x |
| 21 and 10 | 5 → 7 → 9 | 7, 9 | 2y + 2x |
| 3 and 38 | 5 → 7 → 8 | 7, 8 | y + 2x |

At 19 the latest mark from 40 rises from 1 to 4 in the first pair and from 1 to 7 in the second. Price an unchanged mark at y and a rise of three at x, as in the [clock test](FORTY.md). If 19 keeps these positive prices across placements, both duration differences equal **y**. Comparing only the total mark change loses this distinction, even with both routes tied. Bypassing 10 as a relay still permits 10 to affect handling.

**Controls.** The [936 and 104 split](FRONTS.md) repeats the first three applicable rows. At 20 each the first two rows still confirm via 21 and 38, but row one's competing return never completes in the book. With 3 and 38 funding, only the branch through 10 completes the return from 40[4] to 19[6].

On all 144 [104 contrasts](../../phase_marks/ENCLOSED.md) with 103 units added at 10, the bypass gives 2 → 8 → 6 and 5 → 15 → 9. The other branch arrives one receipt earlier **on each leg**. By 19[5] and 19[8] observer 19 already knows marks 10 and 16. Neither bypass is a fresh confirmation, even though both intervals cost 2y + 2x.

[Replay](bypass.py) with `python3 -IBS bypass.py`. It reconstructs marks from the books and checks the carried marks where archived. These retrospective comparisons test receipt order and a conditional clock rule. Physical travel times remain open.
