# How much consecutive history does 170 need?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Observer 170 can reproduce the [two longest payment counts](README.md) with a strictly increasing local counter. Charge every signed entry by the same rule, using the current entry and the **previous fourteen**. Thirteen previous entries cannot suffice, even with the six running totals by direction and neighbour.

This minimum applies to additive counters using a consecutive window. A [memory that retains selected entries](MEMORY.md) has different resources. The charges were selected on the 2,904 comparisons. They give a local representation of two path counts. Interpreting them as durations would require a physical calibration.

## A positive rule

Start at the local purchase boundary. Write `A`, `B`, `C` for receipts from 131, 135, 215 respectively, and `a`, `b`, `c` for issues to the same neighbours. At every entry add one, except when the most recent fifteen letters including this entry match a row below. Then add the listed amount instead.

| Fifteen letters | Amount |
|---|---:|
| `ABcbCaABcbCaABc` | 3 |
| `ABcbCaBcACbaABc` | 3 |
| `AaAcBCbaABcbCaA` | 3 |
| `AaAcBCbaAcBCbaA` | 2 |
| `AaAcBCbaBcACbaB` | 3 |
| `BCbaAcBCbaABcbB` | 2 |

Read the counter **after** the second, third and eighth receipts from 135. The first difference is always 6. The second is 24 on 192 books and 26 on 2,712. Both equal the longest payment counts in the corresponding intervals at 170 and 131. The pairs of signed interval words take ten distinct values. No identical pair gives two different answers.

## Why a shorter window fails

With 170 on opening A compare four purchases. The first two use the ordinary three-buyer menu. The last two use [eight buyers with an extra unit at the named reader](README.md). Count entries from one after the boundary.

| Row | Extra buyers | Load | 15–17 | 31–33 | Second count |
|---|---|---|---|---|---:|
| 1 | 0, 12, 71 | None | `BbA` | `ABc` | 26 |
| 2 | 44, 50, 71 | None | `BbA` | `BcA` | 24 |
| 3 | 0, 14, 27, 29, 31, 46, 50, 71 | 106 | `ABb` | `BcA` | 24 |
| 4 | 0, 14, 29, 31, 44, 46, 50, 71 | 77 | `ABb` | `ABc` | 24 |

All other entries through the last stop agree. The three stops are entries 5, 11 and 35. The two early blocks are permutations, so the six running totals agree again at entry 17. A window ending at 31 must reach back **fourteen** positions to see entry 17. No shorter window can see both differences at once.

At every step the two available inputs in rows 1 and 3 are therefore the two inputs in rows 2 and 4, possibly exchanged. This still holds when each input includes all six totals before the step. Give any one function of these inputs the job of assigning the increment. It cannot consult the accumulated date, any extra stored bit or another observer’s reports. The sums of the second increments must agree across the two pairs. The first increments are identical. For any positive first increment the resulting ratios must satisfy
$$
 R_1+R_3=R_2+R_4.
$$
The target ratios violate this by $1/3$, forcing absolute error at least $1/12$ on some row. Changing units and origins independently on each purchase preserves the ratios.

Run `python3 -IBS window.py` here. The [replay](window.py) checks the four rows position by position and recomputes both observers’ path counts from [the signed entries](paths.py) on the 2,712 original and 192 additional comparisons. No claim is made about intermediate stops or a later purchase.
