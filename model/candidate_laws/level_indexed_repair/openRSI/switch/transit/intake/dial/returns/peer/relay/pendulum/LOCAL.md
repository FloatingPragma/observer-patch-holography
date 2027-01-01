# Which operation must 170 remember?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** A single bit from 170’s own signed book predicts which count 106 will report on the [exchange with 77](compare.py). A timer adding fixed charges for each local operation can miss the answer even when it sees the complete running totals and the previous operation.

Use the [pulse preparation](../PULSES.md). At 170 let $B_i$ be receipt $i$ from 135 after the purchase boundary. At each of $B_2,B_3,B_8$ count completed transactions on 106–77 in the payment past of that stop, counting either direction at its receiving end. The same counts apply at 131’s corresponding stops $A_1,A_2,A_6$. The totals are 3, 6 and either 18 or 19. Thus the second increment divided by the first is 4 or $13/3$. This comparison of counts needs no delay hypothesis. Interpreting the ratio as a duration ratio needs an independent premise.

## Four purchases on A

Number 170’s local entries from one at the purchase. The three stops are entries 5, 11 and 35 here. Entry 30 always pays 131. Entry 31 is lifetime receipt 32.

| Extra buyers | Entry 29 | Entry 31 | Second increment at 106–77 |
|---|---|---|---:|
| 0, 12, 50 | Receive from 215 | Receive from 131 | 13 |
| 0, 44, 50 | Pay 135 | Receive from 131 | 13 |
| 0, 50, 71 | Pay 135 | Receive from 135 | 13 |
| 44, 50, 71 | Receive from 215 | Receive from 135 | 12 |

**Obstruction.** At each entry let 170 add any fixed function of its six preceding counts by partner and direction, its immediately previous signed entry and its current signed entry. The function can use the position, stock and ready door since 170 gets no grant, starts with the same opening and pays through cyclic doors. It can use signed weights. Give it no further memory of order, access to the accumulating date when choosing a charge, or other reports.

The first eleven entries coincide. At every position from 12 through 35 the pair of inputs in rows 1 and 3 is the pair in rows 2 and 4, possibly exchanged. The [exact replay](local.py) checks this one position at a time. The two sums of second increments must agree. Dividing each increment by the common positive first increment preserves equality, even with a fresh origin and unit in each trial. The target ratios violate it by $1/3$. **The largest absolute ratio error is at least $1/12$.**

## A local test before the last pulse

Let $X$ indicate that entry 29 differs from a receipt from 215. Let $Y$ indicate that entry 31 differs from a receipt from 135. The two intervals contain three and twelve issues at 170. An additive comparison attains the bound by counting issues and adding $1/2$ for $X$, $1/4$ at entry 30 and $1/2$ for $Y$. Its second increment misses by exactly $1/4$ in every case.

Keep $X$ through entry 30 instead. At entry 31 predict the short count precisely if both bits are zero. Counting issues plus one extra unit for $X\lor Y$ now gives the two increments exactly. Rows 3 and 4 have identical running totals, previous entry and current entry at 31. One additional bit is necessary for that decision with those inputs.

The rule was selected after inspecting the books. It agrees on all 2,712 ordinary purchases with two through seven extra buyers, including 72 short cases. On the four rows and all 48 [six- and seven-buyer purchases](../challenge.py) the replay also checks both observers’ causal comparisons with 106–77 directly. On the 48 it checks that the local decision predicts whether 170 has 131’s mark 39 at credit 32. Run `python3 -IBS local.py` here and [the full comparison](compare.py) for all transaction counts. The extra unit is a constructed counter correction. The law supplies no independent physical duration for it.
