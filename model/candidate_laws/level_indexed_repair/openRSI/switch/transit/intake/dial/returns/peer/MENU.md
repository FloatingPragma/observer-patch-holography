# Why two fixed peers fail on 198 purchases

**2a and 2b · observer 186 · q97 · seed 1477.** Give 186 the complete histories of the latest credits delivered from any two fixed opposite-lane observers. Even with unlimited memory, this input fails to determine compatible dates on a larger set of purchases. Three such histories suffice for one assignment. This compares information available in the reports. It does not assume that three registrations can run together on the native apparatus.

## What changed

Use the [198 earlier signed panels](../../../pulse/NEXT.md) at the ordinary priority. On each of A, B and C move one unit from 46 to 14 and add one at each of two distinct buyers among $0,5,12,14,25,27,29,31,44,46,50,71$. Write B/14-29 for one such preparation. The [native replay](acquire.py) registers 186 with 5 on these purchases. It checks both service traversals, including the books before the new grants. At 186 the same 29 signed entries occur on all 198.

Use the [clock assumptions](README.md#the-clock-question), this time with **free origin and unit**. Compare the thirteen successive dates at 186 from lifetime credit 3 to 15. At each date a deterministic reader may use its entire signed history so far and every mark from each of its selected sources through that receipt. It must select the sources once for the whole menu. It cannot read its preparation label, a later mark, or the time when a message was in transit.

## A certificate with eight comparisons

Use $[4,5]_{186}$ as denominator. On both sides of each comparison it is $5R$, proved for each book separately. The two numerator entries are in units of that book’s $R$. They follow by exact elimination on resident payments, with no assumption of equal delays. The last column counts odd sources with at least one different mark **by the end of the numerator**, including the opening.

| Left | Right | Numerator at 186 | Left | Right | Sources that distinguish |
|---|---|---|---:|---:|---:|
| B/14-29 | B/12-29 | [3,9] | 30 | 31 | 27 |
| C/12-46 | C/5-46 | [3,9] | 32 | 31 | 17 |
| C/12-71 | C/14-71 | [3,9] | 32 | 31 | 14 |
| B/25-31 | B/25-46 | [3,9] | 31 | 32 | 11 |
| B/12-50 | B/14-50 | [3,9] | 31 | 30 | 11 |
| B/0-31 | B/0-46 | [4,13] | 58 | 59 | 9 |
| C/29-31 | C/29-46 | [4,7] | 18 | 19 | 4 |
| C/12-29 | C/29-31 | [4,7] | 19 | 18 | 4 |

Unless a selected peer distinguishes a row, 186 must give identical readings up to that stop, hence the same ratio, which contradicts the table even after any affine clock conversion. For the last row the only possible sources are 27, 31, 75 and 139. Try each in turn. Among rows it misses there is no single source common to their distinguishing sets. The [check](stress.py) constructs every set from payment ancestry and exhausts these choices. The eight comparisons were selected after inspecting the data.

## Three suffice

Read 5, 27 and 71. Associate each prefix of their joint marks starting at 186[3] with the [corrected handoff count](../chain/README.md) relative to 186[3]. All repeated prefixes agree on the date. These 2,574 assignments across the menu give 105 distinct thirteen-date sequences and satisfy the close equations. This is a lookup on the tested menu. Only the registration with 5 was taken directly across all 198. The others are the reports computed by the same propagation rule from the matched books.

The old timing prediction $[4,5]/[7,8]=5$ survives on 197 books. On B/0-50 the equations instead require **4**. All 198 satisfy $[7,8]=R$. The lower bound uses only the eight comparisons above.

## A separate test on a measured mark

Freeze the [three-value update](README.md#an-attaining-rule) and the five entries mapping its memory and live mark at receipt 10 to the future 5 mark at 13. On the wider menu these five entries predict 13 correctly, miss 18 and leave 167 unanswered. These are new registrations on previously studied preparations.

How well could any table do after seeing every answer? For each input keep the most frequent outcome. Counting each book once gives sharp ceilings.

| Input available at 186[10] | Distinct inputs | Maximum correct out of 198 |
|---|---:|---:|
| Live mark of 5 | 10 | 131 |
| Live mark and the fixed three-value update | 28 | 155 |
| Entire mark history of 5 | 107 | 193 |

These ceilings concern a future **credit mark**, a different target from the present **date**. There is no assumption about physical probabilities of the 198 purchases. For a comparison with a shorter derivation see [the return times at 131](ECHO.md).
